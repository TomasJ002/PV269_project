#!/usr/bin/env python3

import os
from pathlib import Path
from matplotlib.colors import to_rgb

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import Patch

PROJECT = Path(os.environ["PROJECT"]).resolve()
COHORT = PROJECT / "results/hprc_g4_steps/cohort_v5"
OUTPUT = PROJECT / "results/analysis/17_overview"

CHROMS = [*map(str, range(1, 23)), "X"]
COLORS = {"p": "#3B75AF", "q": "#E1812C"}

# Blends a colour with white; hatching stays dark on top.
def lighten(color, amount=0.65):
    return tuple(c + (1 - c) * amount for c in to_rgb(color))

# Arms extracted in fewer haplotypes than this are not
# comparable to the rest and are drawn faded.
LOW_FRACTION = 0.5

# Slide size; the smallest text stays at 18 pt.
plt.rcParams.update({
    "font.size": 24,
    "axes.labelsize": 24,
    "axes.titlesize": 24,
    "axes.titlelocation": "left",
    "xtick.labelsize": 18,
    "ytick.labelsize": 18,
    "legend.fontsize": 20,
    "legend.frameon": False,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "savefig.dpi": 200,
    "savefig.bbox": "tight",
})

arms = pd.read_csv(COHORT / "g4_by_arm.tsv", sep="\t")
n_hap = arms["sample_id"].nunique()

# One panel per arm, so each box sits right above its chromosome.
fig, axes = plt.subplots(2, 1, figsize=(13.33, 7.5), sharex=True, sharey=True)

for ax, arm in zip(axes, "pq"):
    color = COLORS[arm]

    for i, chrom in enumerate(CHROMS):
        # Every other chromosome gets a light band to guide the eye.
        if i % 2 == 0:
            ax.axvspan(i - 0.5, i + 0.5, color="0.94", zorder=0, linewidth=0)

        values = arms.loc[
            (arms["ref_chrom"] == f"chr{chrom}") & (arms["arm"] == arm),
            "g4_per_100kb",
        ]
        if values.empty:
            ax.text(i, 0.5, "n.d.", transform=ax.get_xaxis_transform(),
                    ha="center", va="center", rotation=90, fontsize=18, color="0.5")
            continue

        low = len(values) / n_hap < LOW_FRACTION

        box = ax.boxplot(
            values,
            positions=[i],
            widths=0.6,
            patch_artist=True,
            medianprops=dict(color="black", linewidth=1.5),
            whiskerprops=dict(color="0.3"),
            capprops=dict(color="0.3"),
            flierprops=dict(
                marker="o", markersize=3,
                markerfacecolor=color, markeredgewidth=0, alpha=0.5,
            ),
        )

        patch = box["boxes"][0]
        patch.set_facecolor(lighten(color) if low else color)
        patch.set_edgecolor("0.3")
        if low:
            patch.set_hatch("//")

    ax.set_ylabel(f"{arm} arm\nG4 per 100 kb", fontsize=20)
    ax.set_xlim(-0.5, len(CHROMS) - 0.5)
    ax.set_ylim(0, None)

axes[1].set_xticks(range(len(CHROMS)))
axes[1].set_xticklabels(CHROMS)
axes[1].set_xlabel("Chromosome")
axes[0].set_title("G4 density per chromosome end")

handles = [
    Patch(facecolor="0.85", edgecolor="0.3", hatch="//",
          label=f"Extracted in < {LOW_FRACTION:.0%} of haplotypes"),
]
fig.legend(
    handles=handles, loc="upper center",
    bbox_to_anchor=(0.5, 0.0), ncol=1,
)

out = OUTPUT / "g4_density_by_arm.png"
fig.savefig(out)
print(f"Saved: {out}")
