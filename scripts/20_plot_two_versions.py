#!/usr/bin/env python3

import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

# plot_style.py sits next to this script.
sys.path.insert(0, str(Path(__file__).resolve().parent))

from plot_style import SLIDE, apply

PROJECT = Path(os.environ["PROJECT"]).resolve()
ALLELES_DIR = PROJECT / "results/analysis/19b_alleles"
OUTPUT = Path(os.environ.get(
    "OUTPUT_DIR", PROJECT / "results/analysis/20_plots"))

ARM = os.environ.get("ARM", "chr17q")

# Loci whose major allele is this frequent, and whose second
# allele is at least MIN_MINOR, carry a common variant.
MAJOR = (0.20, 0.80)
MIN_MINOR = 0.15

# Haplotypes with fewer of those loci read are left out.
MIN_READ = 0.80

MAJOR_COLOR = "#3B75AF"
MINOR_COLOR = "#E1812C"

OUTPUT.mkdir(parents=True, exist_ok=True)
apply()

v = pd.read_csv(ALLELES_DIR / "locus_variants.tsv", sep="\t", index_col=0)
a = pd.read_csv(ALLELES_DIR / "alleles.tsv", sep="\t")

cand = v[
    (v["arm_id"] == ARM)
    & ~v["in_array"]
    & ~v["repeat_unit"]
    & v["major_freq"].between(*MAJOR)
]
top = (
    a[a["locus"].isin(cand.index)]
    .sort_values(["locus", "n_hap"], ascending=[True, False])
    .groupby("locus").head(2)
)
first = top.groupby("locus").nth(0).set_index("locus")
second = top.groupby("locus").nth(1).set_index("locus")
keep = second.index[second["freq"] >= MIN_MINOR]

if len(keep) < 2:
    raise SystemExit(f"{ARM}: fewer than two loci with a common variant")

g = pd.read_pickle(ALLELES_DIR / "genotypes.pkl")
g = g[g["locus"].isin(keep)].copy()
g["locus"] = g["locus"].astype(str)
g["sample_id"] = g["sample_id"].astype(str)

g["code"] = np.where(
    g["allele"] == g["locus"].map(first["allele"]), 1.0,
    np.where(g["allele"] == g["locus"].map(second["allele"]), 0.0, np.nan),
)

m = g.pivot_table(index="sample_id", columns="locus",
                  values="code", aggfunc="first")
order = v.loc[m.columns, "dist_tel"].sort_values().index
m = m[order]
m = m[m.notna().mean(axis=1) >= MIN_READ]

# Linkage between variants: mean r squared over pairs of loci.
r = m.corr().to_numpy()
pairs = r[np.triu_indices_from(r, k=1)]
r2 = np.nanmean(pairs ** 2)

# Haplotypes sorted by the first principal component, so that
# haplotypes sharing alleles sit together.
x = m.fillna(m.mean())
x = x - x.mean()
u, s, _ = np.linalg.svd(x.to_numpy(), full_matrices=False)
pc1 = s[0] ** 2 / (s ** 2).sum()
m = m.iloc[np.argsort(u[:, 0])]

fig, ax = plt.subplots(figsize=SLIDE)
ax.imshow(
    np.ma.masked_invalid(m.to_numpy()),
    aspect="auto", interpolation="nearest",
    cmap=ListedColormap([MINOR_COLOR, MAJOR_COLOR]), vmin=0, vmax=1,
)
ax.set_facecolor("white")

dist = v.loc[m.columns, "dist_tel"].to_numpy() / 1000
ticks = np.linspace(0, len(dist) - 1, min(8, len(dist))).round().astype(int)
ax.set_xticks(ticks)
ax.set_xticklabels([f"{dist[i]:.0f}" for i in ticks])
ax.set_yticks([])
ax.set_xlabel("Variant locus, distance from telomere (kb)")
ax.set_ylabel(f"Haplotypes (n = {len(m)})")
ax.set_title(
    f"{ARM}: alleles of {m.shape[1]} common G4 variants per haplotype",
    x=0.0)

handles = [
    Patch(color=MAJOR_COLOR, label="More common allele"),
    Patch(color=MINOR_COLOR, label="Less common allele"),
    Patch(facecolor="white", edgecolor="0.5", label="Other or no data"),
]
fig.legend(handles=handles, loc="upper center",
           bbox_to_anchor=(0.5, 0.0), ncol=3)

# Methods:
# 1. Loci on the arm whose two most common alleles each reach 15-80 %.
# 2. Each haplotype coded by which of the two alleles it carries there.
# 3. Haplotypes with under 80 % of those loci read are left out.
# 4. Rows sorted by the first principal component of the coded alleles.
out = OUTPUT / f"g4_two_versions_{ARM}.png"
fig.savefig(out)
plt.close(fig)

print(f"{ARM}: {m.shape[1]} variant loci, {len(m)} haplotypes")
print(f"Mean r^2 between variant pairs: {r2:.3f}")
print(f"Variance on the first principal component: {pc1:.1%}")
print(f"Saved: {out}")
