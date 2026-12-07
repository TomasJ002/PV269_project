#!/usr/bin/env python3

import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# plot_style.py sits next to this script.
sys.path.insert(0, str(Path(__file__).resolve().parent))

from plot_style import G4_NO, G4_YES, SLIDE, apply

PROJECT = Path(os.environ["PROJECT"]).resolve()
VARIANTS = PROJECT / "results/analysis/19b_alleles/locus_variants.tsv"
GENOTYPES = PROJECT / "results/analysis/19b_alleles/genotypes.pkl"
OUTPUT = Path(os.environ.get(
    "OUTPUT_DIR", PROJECT / "results/analysis/20_plots"))
ISLANDS = OUTPUT / "islands.tsv"

# Islands made mostly of variable loci; rare-driven ones are repeats.
MIN_VARIABLE = 20

# A haplotype is "all or nothing" when it carries under 20 % or over
# 80 % of the island's G4.
LOW, HIGH = 0.2, 0.8

OUTPUT.mkdir(parents=True, exist_ok=True)
apply()

v = pd.read_csv(VARIANTS, sep="\t", index_col=0)
islands = pd.read_csv(ISLANDS, sep="\t")
islands = islands[(islands["variable"] >= MIN_VARIABLE)
                  & (islands["variable"] > islands["rare"])]

g = pd.read_pickle(GENOTYPES)
# A deleted core counts as absent, as in step 19b.
g["present"] = g["passes"].astype(float)
g.loc[g["allele"] == "-", "present"] = 0.0

rows = []
for _, isl in islands.iterrows():
    name = f"{isl['arm_id']}_{isl['start_kb']}-{isl['end_kb']}kb"
    inside = v[(v["arm_id"] == isl["arm_id"])
               & (v["dist_tel"] >= isl["start_kb"] * 1000)
               & (v["dist_tel"] < isl["end_kb"] * 1000)
               & (v["class"] == "variable")
               & ~v["in_array"] & ~v["repeat_unit"]]
    order = inside.sort_values("dist_tel").index

    # Haplotypes x loci; a missing value means the locus is not covered.
    x = (g[g["locus"].isin(order)]
         .pivot_table(index="sample_id", columns="locus", values="present", aggfunc="max")
         .reindex(columns=order))
    x = x[x.notna().mean(axis=1) >= 0.5]
    if x.shape[0] < 10 or x.shape[1] < 5:
        print(f"{name}: too few haplotypes or loci, skipped")
        continue

    share = x.mean(axis=1)
    all_or_nothing = ((share < LOW) | (share > HIGH)).mean()

    # Linkage between loci: squared correlation over haplotypes.
    r2 = x.corr(min_periods=10).to_numpy() ** 2
    r2 = r2[np.triu_indices_from(r2, k=1)]
    median_r2 = np.nanmedian(r2)

    freq = x.mean(axis=0)
    verdict = ("one block" if all_or_nothing >= 0.8 and median_r2 >= 0.5
               else "independent" if median_r2 < 0.2
               else "mixed")

    rows.append({
        "island": name,
        "n_loci": x.shape[1],
        "n_haplotypes": x.shape[0],
        "freq_median": freq.median(),
        "freq_q25": freq.quantile(0.25),
        "freq_q75": freq.quantile(0.75),
        "all_or_nothing": all_or_nothing,
        "carriers": (share > HIGH).mean(),
        "median_r2": median_r2,
        "verdict": verdict,
    })

    # Haplotypes sorted by how much of the island they carry.
    x = x.loc[share.sort_values(ascending=False).index]
    # White: not covered; grey: no G4; blue: G4.
    img = np.ones(x.shape + (3,))
    img[x.to_numpy() == 1] = plt.matplotlib.colors.to_rgb(G4_YES)
    img[x.to_numpy() == 0] = plt.matplotlib.colors.to_rgb(G4_NO)

    fig, ax = plt.subplots(figsize=SLIDE)
    ax.imshow(img, aspect="auto", interpolation="nearest")
    ax.set_xlabel(f"Variable G4 loci in the island, telomere side first (n = {x.shape[1]})")
    ax.set_ylabel(f"Haplotypes (n = {x.shape[0]})")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(f"{isl['arm_id']} {isl['start_kb']}–{isl['end_kb']} kb: {verdict} "
                 f"(median r² {median_r2:.2f})", loc="left")
    fig.text(0.98, 0.97, "blue: G4   grey: no G4   white: not covered",
             ha="right", va="top", fontsize=18, color="0.35")
    # Methods:
    # 1. Variable loci (step 19) inside one island from islands.tsv.
    # 2. Each haplotype: G4 present, absent (or core deleted), or locus not covered (white).
    # 3. Haplotypes covering under half of the loci left out.
    # 4. Rows sorted by the share of the island's G4 that the haplotype carries.
    fig.savefig(OUTPUT / f"island_{name}.png")
    plt.close(fig)

out = pd.DataFrame(rows)
out.to_csv(OUTPUT / "island_blocks.tsv", sep="\t", index=False, float_format="%.2f")

pd.set_option("display.width", 200)
print(out.to_string(index=False, float_format=lambda x: f"{x:.2f}"))
print(f"Saved: {OUTPUT / 'island_blocks.tsv'} and island_*.png")
