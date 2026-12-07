#!/usr/bin/env python3

import os
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT = Path(os.environ["PROJECT"]).resolve()
VARIANTS = PROJECT / "results/analysis/19b_alleles/locus_variants.tsv"
LOCI = PROJECT / "results/analysis/19_loci/loci.tsv"
OUTPUT = Path(os.environ.get(
    "OUTPUT_DIR", PROJECT / "results/analysis/20_plots"))

# Same bins as the chromomap.
BIN_KB = 2
N_BINS = 50

# A bin belongs to an island when it holds at least this many
# not conserved loci; neighbouring such bins form one island.
MIN_IN_BIN = int(os.environ.get("MIN_IN_BIN", 6))

OUTPUT.mkdir(parents=True, exist_ok=True)

v = pd.read_csv(VARIANTS, sep="\t", index_col=0)

# Coverage and strength live in the loci table.
if LOCI.exists():
    loci = pd.read_csv(LOCI, sep="\t", index_col=0)
    extra = [c for c in ("n_covered", "median_abs_score") if c in loci and c not in v]
    v = v.join(loci[extra])

plain = v[~v["in_array"] & ~v["repeat_unit"]].copy()
plain["bin"] = (plain["dist_tel"] // (BIN_KB * 1000)).clip(0, N_BINS - 1).astype(int)
plain["conserved"] = plain["class"] == "conserved"

rows = []
for arm_id, d in plain.groupby("arm_id"):
    per_bin = d[~d["conserved"]].groupby("bin").size().reindex(range(N_BINS), fill_value=0)
    hot = per_bin.to_numpy() >= MIN_IN_BIN

    # Runs of neighbouring hot bins.
    b = 0
    while b < N_BINS:
        if not hot[b]:
            b += 1
            continue
        e = b
        while e + 1 < N_BINS and hot[e + 1]:
            e += 1

        isl = d[d["bin"].between(b, e)].sort_values("dist_tel")
        classes = isl["class"].value_counts()

        # Repeat copies share a sequence and sit at a steady spacing.
        seqs = isl["major_allele"].dropna()
        seqs = seqs[seqs != "-"]
        shared = seqs.duplicated(keep=False).mean() if len(seqs) else np.nan
        steps = np.diff(isl["dist_tel"].to_numpy())
        steps = steps[steps > 0]
        spacing = np.median(steps) if len(steps) else np.nan
        steady = (np.abs(steps - spacing) <= 0.1 * spacing).mean() if len(steps) else np.nan

        rows.append({
            "arm_id": arm_id,
            "start_kb": b * BIN_KB,
            "end_kb": (e + 1) * BIN_KB,
            "n_loci": len(isl),
            "conserved": classes.get("conserved", 0),
            "variable": classes.get("variable", 0),
            "rare": classes.get("rare", 0),
            "low_coverage": classes.get("low_coverage", 0),
            "median_covered": isl["n_covered"].median() if "n_covered" in isl else np.nan,
            "median_frequency": isl["frequency"].median(),
            "shared_sequence": shared,
            "median_spacing_bp": spacing,
            "steady_spacing": steady,
        })
        b = e + 1

out = pd.DataFrame(rows)
if out.empty:
    print(f"No bins with at least {MIN_IN_BIN} not conserved loci.")
    raise SystemExit

# A first guess at what drives each island.
low_cov = out["low_coverage"] / out["n_loci"] >= 0.5
repeat = (out["shared_sequence"] >= 0.5) | (out["steady_spacing"] >= 0.5)
out["likely_cause"] = np.select(
    [low_cov, repeat], ["low coverage", "hidden repeat"], "variable G4")

out = out.sort_values(["arm_id", "start_kb"])
out.to_csv(OUTPUT / "islands.tsv", sep="\t", index=False, float_format="%.2f")

pd.set_option("display.width", 200)
pd.set_option("display.max_columns", None)
show = ["arm_id", "start_kb", "end_kb", "n_loci", "variable", "rare",
        "low_coverage", "median_covered", "shared_sequence",
        "median_spacing_bp", "steady_spacing", "likely_cause"]
print(out[show].to_string(index=False, float_format=lambda x: f"{x:.2f}"))
print(f"\nIslands: {len(out)} (bins with at least {MIN_IN_BIN} not conserved loci)")
print(out["likely_cause"].value_counts().to_string())
print(f"Saved: {OUTPUT / 'islands.tsv'}")
