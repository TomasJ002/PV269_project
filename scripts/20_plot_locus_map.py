#!/usr/bin/env python3

import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.lines import Line2D

# plot_style.py sits next to this script.
sys.path.insert(0, str(Path(__file__).resolve().parent))

from plot_style import ALLELE_COLORS, SLIDE, apply

PROJECT = Path(os.environ["PROJECT"]).resolve()
VARIANTS = PROJECT / "results/analysis/19b_alleles/locus_variants.tsv"
OUTPUT = Path(os.environ.get(
    "OUTPUT_DIR", PROJECT / "results/analysis/20_plots"))

# A conserved arm, the two two-version arms and a repeat-rich one.
ARMS = os.environ.get("ARMS", "chr2p:chr16p:chr17q:chr4q").split(":")

OUTPUT.mkdir(parents=True, exist_ok=True)
apply()

v = pd.read_csv(VARIANTS, sep="\t")

fig, axes = plt.subplots(
    len(ARMS), 1, figsize=SLIDE, sharex=True, sharey=True)

for ax, arm in zip(axes, ARMS):
    d = v[(v["arm_id"] == arm) & ~v["in_array"]]
    rep = d[d["repeat_unit"]]
    plain = d[~d["repeat_unit"]]
    n_common = plain["n_common"].clip(lower=1, upper=3)

    ax.scatter(rep["dist_tel"] / 1000, rep["g4_share"] * 100,
               s=18, facecolors="none", edgecolors="0.55", linewidths=0.8)
    for k, color in ALLELE_COLORS.items():
        sel = plain[n_common == k]
        ax.scatter(sel["dist_tel"] / 1000, sel["g4_share"] * 100,
                   s=18, color=color, linewidths=0)

    ax.set_ylim(-8, 108)
    ax.set_yticks([0, 50, 100])

    # Arm names sit right of the panels, clear of the shared y label.
    ax.text(1.01, 0.5, arm, transform=ax.transAxes,
            ha="left", va="center", fontsize=20)

axes[-1].set_xlim(0, 100)
axes[-1].set_xlabel("Distance from telomere (kb)")
fig.supylabel("Haplotypes with G4 (%)", x=-0.02)
fig.suptitle("G4 loci along four subtelomeres", x=0.02, ha="left")

handles = [
    Line2D([], [], marker="o", ls="", color=ALLELE_COLORS[1],
           label="1 common allele"),
    Line2D([], [], marker="o", ls="", color=ALLELE_COLORS[2],
           label="2"),
    Line2D([], [], marker="o", ls="", color=ALLELE_COLORS[3],
           label="3+"),
    Line2D([], [], marker="o", ls="", markerfacecolor="none",
           markeredgecolor="0.55", label="Repeat unit"),
]
fig.legend(handles=handles, loc="upper center",
           bbox_to_anchor=(0.5, 0.0), ncol=4)

# Methods:
# 1. Classified loci from step 19 on the chosen arms; tandem arrays left out.
# 2. Position: median distance of the locus G4 from each haplotype's telomere.
# 3. Height: share of haplotypes whose sequence there scores >= 1.2 in G4Hunter.
# 4. Colour: alleles carried by >= 5 % of haplotypes; repeat units hollow.
out = OUTPUT / "g4_locus_map.png"
fig.savefig(out)
plt.close(fig)
print(f"Saved: {out}")
