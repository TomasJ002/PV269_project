#!/usr/bin/env python3

import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# plot_style.py sits next to this script.
sys.path.insert(0, str(Path(__file__).resolve().parent))

from plot_style import SLIDE, apply

PROJECT = Path(os.environ["PROJECT"]).resolve()
LIFT = PROJECT / "results/analysis/18_lift"
ARMS_TABLE = PROJECT / "results/hprc_g4_steps/cohort_v5/g4_by_arm.tsv"
OUTPUT = Path(os.environ.get(
    "OUTPUT_DIR", PROJECT / "results/analysis/20_plots"))

ARM = os.environ.get("ARM", "chr16p")

# The two versions of chr16p are split by an empty gap in G4
# density at 225-349 per 100 kb.
SPLIT = float(os.environ.get("SPLIT", "275"))

BIN = 1_000

# G4 density is drawn only where this many haplotypes have sequence.
MIN_HAPS = 20

# A stretch where the versions' coverage differs this much is
# reported as a region that one version lacks.
MIN_GAP = 0.5

HIGH_COLOR = "#3B75AF"
LOW_COLOR = "#E1812C"

OUTPUT.mkdir(parents=True, exist_ok=True)
apply()

arms = pd.read_csv(ARMS_TABLE, sep="\t")
dens = arms[
    (arms["ref_chrom"] == ARM[:-1]) & (arms["arm"] == ARM[-1])
].set_index("sample_id")["g4_per_100kb"]
version = pd.Series(np.where(dens >= SPLIT, "high", "low"), index=dens.index)

blocks = pd.read_csv(LIFT / "aligned_blocks.tsv", sep="\t")
b = blocks[(blocks["arm_id"] == ARM) & blocks["sample_id"].isin(version.index)]
system = b["ref_system"].iloc[0]

lo = int(b["ref_start"].quantile(0.01)) // BIN * BIN
hi = int(np.ceil(b["ref_end"].quantile(0.99) / BIN)) * BIN
mids = np.arange(lo, hi, BIN) + BIN // 2

samples = sorted(b["sample_id"].unique())
row = {s: i for i, s in enumerate(samples)}

# A haplotype covers a bin when an alignment holds its midpoint.
cover = np.zeros((len(samples), len(mids)), dtype=bool)
for s, start, end in zip(b["sample_id"], b["ref_start"], b["ref_end"]):
    i0, i1 = np.searchsorted(mids, [start, end])
    cover[row[s], i0:i1] = True

g = pd.read_pickle(LIFT / "g4_lifted.pkl")
g = g[
    (g["arm_id"].astype(str) == ARM)
    & (g["lift_status"] == "lifted")
    & ~g["telomeric"]
]
g = g[g["sample_id"].astype(str).isin(row)]

counts = np.zeros_like(cover, dtype=float)
idx = np.searchsorted(mids - BIN // 2, g["ref_start"].to_numpy(), side="right") - 1
ok = (idx >= 0) & (idx < len(mids))
np.add.at(
    counts,
    (g["sample_id"].astype(str).map(row).to_numpy()[ok], idx[ok]),
    1,
)

ver = version.reindex(samples).to_numpy()

fig, axes = plt.subplots(2, 1, figsize=SLIDE, sharex=True)
x = mids / 1000

summary = {}
for name, color in (("high", HIGH_COLOR), ("low", LOW_COLOR)):
    m = ver == name
    frac = cover[m].mean(axis=0)
    n_cov = cover[m].sum(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        g4 = counts[m].sum(axis=0) / n_cov

    # A mean over a handful of haplotypes is noise; leave it out.
    g4[n_cov < MIN_HAPS] = np.nan
    summary[name] = frac
    label = f"{name.capitalize()} G4 version (n = {m.sum()})"
    axes[0].plot(x, frac * 100, color=color, lw=2, label=label)
    axes[1].plot(x, g4, color=color, lw=2)

axes[0].set_ylim(-5, 105)
axes[0].set_yticks([0, 50, 100])
axes[0].set_ylabel("Haplotypes\nwith sequence (%)")
fig.legend(loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=2)
axes[1].set_ylabel("G4 per haplotype\nper kb")
axes[1].set_xlabel(f"Position on {system} {ARM[:-1]} (kb)"
                   if system == "CHM13" else
                   f"Position in reference haplotype window (kb)")
fig.suptitle(f"{ARM}: sequence and G4 along the two versions",
             x=0.02, ha="left")

# Methods:
# 1. Haplotypes split by G4 density on the arm at 275 per 100 kb (step 17).
# 2. Alignments of each 100 kb window to the reference (step 18), in 1 kb bins.
# 3. Top: share of haplotypes of each version with an alignment over the bin.
# 4. Bottom: lifted, non-telomeric G4 per covering haplotype in each bin,
#    drawn where at least 20 haplotypes of the version cover the bin.
out = OUTPUT / f"g4_{ARM}_versions_along.png"
fig.savefig(out)
plt.close(fig)

# Stretches that one version has and the other mostly lacks.
gap = summary["high"] - summary["low"]
diff = np.abs(gap) >= MIN_GAP
print(f"{ARM}: {np.sum(ver == 'high')} high, {np.sum(ver == 'low')} low haplotypes")
print(f"Bins where the versions' coverage differs by >= {MIN_GAP:.0%}:")
start = None
for i, d in enumerate(np.r_[diff, False]):
    if d and start is None:
        start = i
    elif not d and start is not None:
        side = "high" if gap[start:i].mean() > 0 else "low"
        print(f"  {mids[start] / 1000 - 0.5:.0f}-{mids[i - 1] / 1000 + 0.5:.0f} kb: "
              f"present mainly in the {side} version")
        start = None

print(f"Saved: {out}")
