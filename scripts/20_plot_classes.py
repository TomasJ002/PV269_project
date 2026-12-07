#!/usr/bin/env python3

import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

# plot_style.py sits next to this script.
sys.path.insert(0, str(Path(__file__).resolve().parent))

from plot_style import CHROMS, CLASS_COLORS, SLIDE, apply

PROJECT = Path(os.environ["PROJECT"]).resolve()
VARIANTS = PROJECT / "results/analysis/19b_alleles/locus_variants.tsv"
ARM_SUMMARY = PROJECT / "results/analysis/17_overview/arm_summary.tsv"
OUTPUT = Path(os.environ.get(
    "OUTPUT_DIR", PROJECT / "results/analysis/20_plots"))

CLASSES = ["conserved", "variable", "rare"]

# Arms with fewer classified loci are marked as not determined.
MIN_LOCI = 20

# Arms extracted in fewer haplotypes than this rest on far fewer
# people than the rest and get a star.
LOW_FRACTION = 0.5

OUTPUT.mkdir(parents=True, exist_ok=True)
apply()

v = pd.read_csv(VARIANTS, sep="\t")

# Repeat units and tandem arrays count copies, not single G4.
plain = v[~v["in_array"] & ~v["repeat_unit"]]

counts = (
    pd.crosstab(plain["arm_id"], plain["class"])
    .reindex(columns=CLASSES, fill_value=0)
)
total = counts.sum(axis=1)
share = counts.div(total, axis=0)

fraction = pd.read_csv(ARM_SUMMARY, sep="\t", index_col=0)["fraction"]

fig, axes = plt.subplots(2, 1, figsize=SLIDE, sharex=True)
x = np.arange(len(CHROMS))

for ax, side in zip(axes, "pq"):
    ids = [f"chr{c}{side}" for c in CHROMS]
    ok = np.array([total.get(i, 0) >= MIN_LOCI for i in ids])
    bottom = np.zeros(len(ids))

    for cls in CLASSES:
        h = np.array([
            share.at[i, cls] * 100 if i in share.index else 0
            for i in ids
        ]) * ok
        ax.bar(x, h, bottom=bottom, width=0.8, color=CLASS_COLORS[cls])
        bottom += h

    for xi in x[~ok]:
        ax.text(xi, 50, "n.d.", ha="center", va="center",
                rotation=90, fontsize=18, color="0.4")

    for xi, i in zip(x, ids):
        if fraction.get(i, 1) < LOW_FRACTION and total.get(i, 0) >= MIN_LOCI:
            ax.text(xi, 101, "*", ha="center", va="bottom",
                    fontsize=20, color="0.3", clip_on=False)

    ax.set_ylim(0, 100)
    ax.set_yticks([0, 50, 100])
    ax.set_ylabel(f"{side} arm", rotation=0, ha="right", va="center")

axes[-1].set_xticks(x)
axes[-1].set_xticklabels(CHROMS)
axes[-1].set_xlabel("Chromosome")
fig.supylabel("G4 loci (%)", x=0.0)
fig.suptitle(
    "Share of conserved G4 loci differs between chromosome arms",
    x=0.02, ha="left",
)

handles = [
    Patch(color=CLASS_COLORS["conserved"], label="Conserved (G4 in ≥ 95 %)"),
    Patch(color=CLASS_COLORS["variable"], label="Variable (5–95 %)"),
    Patch(color=CLASS_COLORS["rare"], label="Rare (< 5 %)"),
    Line2D([], [], ls="", marker="$*$", markersize=14, color="0.3",
           label=f"Arm extracted in < {LOW_FRACTION:.0%} of haplotypes"),
]
fig.legend(handles=handles, loc="upper center",
           bbox_to_anchor=(0.5, 0.0), ncol=2)

# Methods:
# 1. Loci from step 19 with at least 50 haplotypes aligned across them.
# 2. Repeat units and tandem-array loci left out; they count copies.
# 3. Class by the share of covered haplotypes with a G4 called there.
# 4. Arms with fewer than 20 classified loci marked n.d.
# 5. Star: arm extracted in under half of the haplotypes (step 17).
out = OUTPUT / "g4_classes_by_arm.png"
fig.savefig(out)
plt.close(fig)

table = counts.assign(loci=total, conserved_share=share["conserved"].round(3))
print(table.to_string())
print(f"Saved: {out}")
