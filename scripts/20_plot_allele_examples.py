#!/usr/bin/env python3

import os
import re
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

# plot_style.py sits next to this script.
sys.path.insert(0, str(Path(__file__).resolve().parent))

from plot_style import G4_NO, G4_YES, SLIDE, apply

PROJECT = Path(os.environ["PROJECT"]).resolve()
ALLELES = PROJECT / "results/analysis/19b_alleles/alleles.tsv"
VARIANTS = PROJECT / "results/analysis/19b_alleles/locus_variants.tsv"
OUTPUT = Path(os.environ.get(
    "OUTPUT_DIR", PROJECT / "results/analysis/20_plots"))

# Chosen loci, or the best covered switching loci, canonical G4 first.
LOCI = [x for x in os.environ.get("LOCI", "").split(":") if x]
N_EXAMPLES = 4
MIN_FREQ = 0.10

# G4Hunter window and threshold, as in the pipeline.
WINDOW = 25
THRESHOLD = 1.2

# Four runs of at least three G with loops of 1-7 nt.
CANONICAL = re.compile(r"(?:G{3,}[ACGTN]{1,7}){3}G{3,}")
G_RUN = re.compile(r"G{3,}")

# Colour of the base that differs between the two alleles.
VARIANT = "#C0392B"
VARIANT_BG = "#F7D4CF"

# DejaVu Sans Mono glyphs are 0.602 em wide, so a base's place is known in points.
SEQ_SIZE = 20
CHAR_W = 0.602 * SEQ_SIZE
PAD = 8

# Baseline below the bar centre, so the capitals sit centred on the bar.
BASELINE = -0.36 * SEQ_SIZE

OUTPUT.mkdir(parents=True, exist_ok=True)
apply()

a = pd.read_csv(ALLELES, sep="\t")
v = pd.read_csv(VARIANTS, sep="\t", index_col=0)

common = a[(a["freq"] >= MIN_FREQ) & ~a["repeat_unit"]]


def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))


def base_scores(s):
    # G4Hunter: a G in a run of n scores n (at most 4), a C scores -n.
    out = [0] * len(s)
    i = 0
    while i < len(s):
        j = i
        while j < len(s) and s[j] == s[i]:
            j += 1
        n = min(j - i, 4)
        for k in range(i, j):
            out[k] = n if s[i] == "G" else -n if s[i] == "C" else 0
        i = j
    return out


def best_window(s):
    # Start and mean score of the highest-scoring window.
    sc = base_scores(s)
    w = min(WINDOW, len(s))
    start = max(range(len(s) - w + 1), key=lambda p: sum(sc[p:p + w]))
    return start, sum(sc[start:start + w]) / w


def describe(g):
    # The G4 allele's best window, applied to both alleles, on the G-rich strand.
    g4 = g[g["g4_share"] >= 0.5]["allele"].iloc[0]
    other = g[g["g4_share"] < 0.5]["allele"].iloc[0]
    if best_window(revcomp(g4))[1] > best_window(g4)[1]:
        g4, other = revcomp(g4), revcomp(other)
    start, score = best_window(g4)
    w = min(WINDOW, len(g4))
    win_g4, win_other = g4[start:start + w], other[start:start + w]
    diff = [i for i, (p, q) in enumerate(zip(win_g4, win_other)) if p != q]
    return {
        "win_g4": win_g4,
        "win_other": win_other,
        "diff": diff,
        "score_g4": score,
        "score_other": sum(base_scores(other)[start:start + w]) / w,
        "canonical": bool(CANONICAL.search(win_g4)),
    }


def single_base(g):
    x, y = g["allele"].tolist()
    return len(x) == len(y) and sum(p != q for p, q in zip(x, y)) == 1


# Two common alleles one base apart, of which one is a predicted G4.
switch = common.groupby("locus").filter(
    lambda g: len(g) == 2
    and (g["g4_share"] >= 0.5).sum() == 1
    and single_base(g))

info = pd.DataFrame(
    {locus: describe(g) for locus, g in switch.groupby("locus")}).T
info = info[info["diff"].map(len) == 1]
info["arm_id"] = v.loc[info.index, "arm_id"]
info["n_seq"] = v.loc[info.index, "n_seq"]

print(f"Single-base switching loci: {switch['locus'].nunique()}")
print(f"  variant inside the G4 window: {len(info)}")
print(f"  canonical G4 (4 runs of >= 3 G): {int(info['canonical'].sum())}")

if not LOCI:
    best = (info.sort_values(["canonical", "n_seq"], ascending=False)
            .drop_duplicates("arm_id"))
    LOCI = best.index[:N_EXAMPLES].tolist()


def write_sequence(ax, yi, seq, marks, run_color):
    # Each base sits centred in its own cell on one shared baseline, so a
    # bold or round letter cannot shift; the variant gets a highlight box
    # and runs of G an underline.
    n = len(seq)
    runs = {i for m in G_RUN.finditer(seq) for i in range(m.start(), m.end())}
    kw = dict(xy=(0, yi), xycoords=("axes fraction", "data"),
              textcoords="offset points", ha="center", va="baseline",
              fontfamily="monospace", fontsize=SEQ_SIZE)
    for i, c in enumerate(seq):
        x = -PAD - (n - i - 0.5) * CHAR_W
        if i in marks:
            ax.annotate(c, xytext=(x, BASELINE), color=VARIANT, fontweight="bold",
                        bbox=dict(boxstyle="square,pad=0.05", facecolor=VARIANT_BG,
                                  edgecolor="none"), zorder=2, **kw)
        else:
            ax.annotate(c, xytext=(x, BASELINE), zorder=4, **kw)
        if i in runs:
            ax.annotate("_", xytext=(x, BASELINE - 0.3 * SEQ_SIZE),
                        color=run_color, fontweight="bold", zorder=3, **kw)


fig, axes = plt.subplots(len(LOCI), 1, figsize=SLIDE, sharex=True)
if len(LOCI) == 1:
    axes = [axes]

# Room for each panel's title above the bars of the panel before.
fig.subplots_adjust(hspace=0.8)

for ax, locus in zip(axes, LOCI):
    g = common[common["locus"] == locus].sort_values("freq", ascending=False)
    d = info.loc[locus]

    y = list(range(len(g)))[::-1]
    for yi, (_, row) in zip(y, g.iterrows()):
        is_g4 = row["g4_share"] >= 0.5
        seq = d["win_g4"] if is_g4 else d["win_other"]
        score = d["score_g4"] if is_g4 else d["score_other"]
        ax.barh(yi, row["freq"] * 100, color=G4_YES if is_g4 else G4_NO, height=0.7)
        ax.text(row["freq"] * 100 + 1, yi,
                f"{row['freq']:.0%}   score {score:.2f}", va="center", fontsize=18)
        write_sequence(ax, yi, seq, d["diff"], G4_YES if is_g4 else "0.55")

    ax.set_yticks(y)
    ax.set_yticklabels([])
    ax.set_xlim(0, 100)
    row = v.loc[locus]
    ax.set_title(
        f"{row['arm_id']}, {row['dist_tel'] / 1000:.0f} kb from telomere, "
        f"n = {row['n_seq']}", fontsize=18)

axes[-1].set_xlabel("Haplotypes (%)")
fig.suptitle("Single-base variants change predicted subtelomeric G4",
             x=0.02, ha="left")

handles = [
    Patch(color=G4_YES, label=f"Predicted G4 (score ≥ {THRESHOLD})"),
    Patch(color=G4_NO, label="Below threshold"),
    Patch(facecolor=VARIANT_BG, edgecolor=VARIANT, label="Variant base"),
    Line2D([], [], color=G4_YES, linewidth=4, label="Run of ≥ 3 G"),
]
fig.legend(handles=handles, loc="upper center",
           bbox_to_anchor=(0.5, 0.0), ncol=4, fontsize=18)

# Methods:
# 1. Loci with two alleles of >= 10 % one base apart, one a predicted G4; repeats left out.
# 2. Shown: the 25-nt window with the highest G4Hunter score in the G4 allele,
#    the same positions in the other allele, on the G-rich strand.
# 3. Score: mean G4Hunter base score of that window (G in a run of n: n, at most 4).
# 4. Examples: canonical G4 (four runs of >= 3 G, loops 1-7 nt) first, then by coverage.
out = OUTPUT / "g4_allele_examples.png"
fig.savefig(out)
plt.close(fig)

print(info.loc[LOCI, ["arm_id", "win_g4", "win_other", "score_g4",
                      "score_other", "canonical"]].to_string())
print(f"Saved: {out}")
