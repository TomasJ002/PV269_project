#!/usr/bin/env python3

import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch

# plot_style.py sits next to this script.
sys.path.insert(0, str(Path(__file__).resolve().parent))

from plot_style import CLASS_COLORS, SLIDE, apply

PROJECT = Path(os.environ["PROJECT"]).resolve()
VARIANTS = PROJECT / "results/analysis/19b_alleles/locus_variants.tsv"
LOCI = PROJECT / "results/analysis/19_loci/loci.tsv"
OUTPUT = Path(os.environ.get(
    "OUTPUT_DIR", PROJECT / "results/analysis/20_plots"))

CLASSES = ["conserved", "variable", "rare"]
DIST_BIN = 10_000

OUTPUT.mkdir(parents=True, exist_ok=True)
apply()

v = pd.read_csv(VARIANTS, sep="\t", index_col=0)
score = pd.read_csv(LOCI, sep="\t", index_col=0)["median_abs_score"]
v = v.join(score)

# Repeat units and tandem arrays count copies, not single G4.
plain = v[~v["in_array"] & ~v["repeat_unit"]].copy()

# Class by distance from the telomere.
plain["dist_bin"] = (plain["dist_tel"] // DIST_BIN).clip(upper=9).astype(int)
counts = (
    pd.crosstab(plain["dist_bin"], plain["class"])
    .reindex(index=range(10), columns=CLASSES, fill_value=0)
)
share = counts.div(counts.sum(axis=1), axis=0) * 100

fig, ax = plt.subplots(figsize=SLIDE)
x = np.arange(10)
bottom = np.zeros(10)
for cls in CLASSES:
    ax.bar(x, share[cls], bottom=bottom, width=0.8, color=CLASS_COLORS[cls])
    bottom += share[cls].to_numpy()

ax.set_xticks(x)
ax.set_xticklabels([f"{i * 10}–{i * 10 + 10}" for i in x])
ax.set_xlabel("Distance from telomere (kb)")
ax.set_ylabel("G4 loci (%)")
ax.set_ylim(0, 100)
ax.set_title("Class of G4 loci by distance from the telomere", x=0.0, pad=16)

handles = [
    Patch(color=CLASS_COLORS["conserved"], label="Conserved (G4 in ≥ 95 %)"),
    Patch(color=CLASS_COLORS["variable"], label="Variable (5–95 %)"),
    Patch(color=CLASS_COLORS["rare"], label="Rare (< 5 %)"),
]
fig.legend(handles=handles, loc="upper center",
           bbox_to_anchor=(0.5, 0.0), ncol=3)

# Methods:
# 1. Classified loci from step 19; repeat units and tandem arrays left out.
# 2. Distance: median distance of the locus G4 from each haplotype's telomere.
# 3. Loci grouped in 10 kb bins; bars show each class's share per bin.
out = OUTPUT / "g4_classes_by_distance.png"
fig.savefig(out)
plt.close(fig)
print("Loci per 10 kb bin and class:")
print(counts.assign(total=counts.sum(axis=1)).to_string())
print(f"Saved: {out}")

# G4 strength by class, as the best 25-nt window score of the
# haplotypes that form the G4. The region score that G4Hunter
# reports averages merged windows and runs below the threshold.
geno = pd.read_pickle(
    PROJECT / "results/analysis/19b_alleles/genotypes.pkl")
geno = geno[geno["passes"]]
strength = (
    geno.groupby(geno["locus"].astype(str))["max_score"].median()
    .rename("strength")
)
plain = plain.join(strength)

fig, ax = plt.subplots(figsize=SLIDE)
data = [plain.loc[plain["class"] == c, "strength"].dropna() for c in CLASSES]
box = ax.boxplot(
    data, widths=0.6, patch_artist=True, showfliers=False,
    medianprops=dict(color="black", linewidth=2),
)
for patch, cls in zip(box["boxes"], CLASSES):
    patch.set_facecolor(CLASS_COLORS[cls])

ax.axhline(1.2, color="0.4", ls="--", lw=1.2)
ax.text(0.55, 1.2, "threshold 1.2", va="bottom", ha="left",
        fontsize=18, color="0.4")
ax.set_xticks([1, 2, 3])
ax.set_xticklabels([f"{c.capitalize()}\n(n = {len(d):,})"
                    for c, d in zip(CLASSES, data)])
ax.set_ylabel("G4Hunter score where\nthe G4 forms")
ax.set_title("G4 strength by locus class", x=0.0)

# Methods:
# 1. Classified loci from step 19; repeat units and tandem arrays left out.
# 2. Per haplotype: best 25-nt G4Hunter window over the locus core and 12 bp flanks.
# 3. Per locus: median of that score over the haplotypes where it reaches 1.2.
# 4. Boxes show the quartiles, whiskers 1.5 times the interquartile range.
out = OUTPUT / "g4_strength_by_class.png"
fig.savefig(out)
plt.close(fig)

print("\nMedian G4 strength where it forms, by class:")
for c, d in zip(CLASSES, data):
    print(f"  {c}: {d.median():.2f} (n = {len(d):,})")
print(f"Saved: {out}")
