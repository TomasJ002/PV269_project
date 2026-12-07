#!/usr/bin/env python3

import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import cm
from matplotlib.colors import Normalize
from matplotlib.ticker import MaxNLocator

# plot_style.py sits next to this script.
sys.path.insert(0, str(Path(__file__).resolve().parent))

from plot_style import CHROMS, SLIDE, apply

PROJECT = Path(os.environ["PROJECT"]).resolve()
VARIANTS = PROJECT / "results/analysis/19b_alleles/locus_variants.tsv"
OUTPUT = Path(os.environ.get(
    "OUTPUT_DIR", PROJECT / "results/analysis/20_plots"))

WINDOW_KB = 100
BIN_KB = 2
N_BINS = WINDOW_KB // BIN_KB

# Each colour scale tops out at this percentile of the non-empty
# bins, so that a few dense bins do not wash out the rest.
TOP_PERCENTILE = 98

# One map per class, all with the same layout.
MAPS = [
    ("conserved", "Blues", "Conserved G4 (in ≥ 95 % of haplotypes)"),
    ("variable", "Oranges", "Variable G4 (in 5–95 % of haplotypes)"),
    ("rare", "Greys", "Rare G4 (in < 5 % of haplotypes)"),
]

OUTPUT.mkdir(parents=True, exist_ok=True)
apply()

v = pd.read_csv(VARIANTS, sep="\t", index_col=0)

# Repeat units and tandem arrays count copies, not single G4.
plain = v[~v["in_array"] & ~v["repeat_unit"]].copy()
plain["bin"] = (plain["dist_tel"] // (BIN_KB * 1000)).clip(0, N_BINS - 1).astype(int)
arms = set(plain["arm_id"])


def draw(cls, cmap_name, title):
    counts = {}
    for arm_id, d in plain[plain["class"] == cls].groupby("arm_id"):
        counts[arm_id] = np.bincount(d["bin"], minlength=N_BINS)[:N_BINS]

    stack = np.concatenate(list(counts.values()))
    top = max(1, np.percentile(stack[stack > 0], TOP_PERCENTILE))
    cmap = plt.get_cmap(cmap_name)
    norm = Normalize(0, top)

    fig = plt.figure(figsize=(SLIDE[0], SLIDE[1] * 1.25))
    gs = fig.add_gridspec(
        len(CHROMS), 3, width_ratios=[1, 0.07, 1],
        hspace=0.35, wspace=0.0,
        left=0.04, right=0.98, top=0.93, bottom=0.17,
    )

    for r, chrom in enumerate(CHROMS):
        for c, side in ((0, "p"), (2, "q")):
            ax = fig.add_subplot(gs[r, c])
            arm_id = f"chr{chrom}{side}"

            if arm_id in arms:
                m = counts.get(arm_id, np.zeros(N_BINS))
                # White where a bin holds no locus; otherwise the scale,
                # starting light so that one locus is still visible.
                rgba = cmap(0.2 + 0.8 * norm(np.clip(m, 0, top)))
                img = np.where(m[:, None] > 0, rgba, [1, 1, 1, 1])[None]
                # The q telomere sits on the right, as on the chromosome.
                if side == "q":
                    img = img[:, ::-1]
                ax.imshow(img, aspect="auto", interpolation="nearest",
                          extent=(0, WINDOW_KB, 1, 0))
            else:
                ax.set_facecolor("0.93")
                ax.text(WINDOW_KB / 2, 0.5, "n.d.", ha="center", va="center",
                        fontsize=14, color="0.4")

            ax.set_xlim(0, WINDOW_KB)
            ax.set_ylim(1, 0)
            ax.set_yticks([])
            for spine in ax.spines.values():
                spine.set_visible(True)
                spine.set_color("0.75")
                spine.set_linewidth(0.6)

            if r < len(CHROMS) - 1:
                ax.set_xticks([])
            else:
                # 100 kb is left out so that the p and q labels do not meet.
                labels = [0, 25, 50, 75]
                ticks = labels if side == "p" else [WINDOW_KB - t for t in labels]
                ax.set_xticks(ticks)
                ax.set_xticklabels(labels)
                ax.set_xlabel(
                    "kb from p telomere" if side == "p" else "kb from q telomere",
                    fontsize=18)

        lab = fig.add_subplot(gs[r, 1])
        lab.axis("off")
        lab.text(0.5, 0.5, chrom, ha="center", va="center", fontsize=16)

    fig.suptitle(title, x=0.04, ha="left")

    cax = fig.add_axes([0.35, 0.045, 0.3, 0.018])
    cb = fig.colorbar(cm.ScalarMappable(norm=norm, cmap=cmap),
                      cax=cax, orientation="horizontal")
    cb.set_label(f"G4 loci per {BIN_KB} kb", fontsize=16)
    cb.ax.tick_params(labelsize=14)
    # Loci are counted, so the scale shows whole numbers only.
    cb.ax.xaxis.set_major_locator(MaxNLocator(integer=True))

    # Methods:
    # 1. Classified loci from step 19; repeat units and tandem arrays left out.
    # 2. Position: median distance of the locus G4 from each haplotype's telomere.
    # 3. Loci of one class counted in 2 kb bins along each arm end.
    # 4. Colour strength: number of loci in the bin, capped at the 98th percentile.
    out = OUTPUT / f"g4_chromomap_{cls}.png"
    fig.savefig(out)
    plt.close(fig)

    print(f"{cls}: {int(stack.sum())} loci, colour scale top {top:.0f} per bin, saved {out}")


for cls, cmap_name, title in MAPS:
    draw(cls, cmap_name, title)
