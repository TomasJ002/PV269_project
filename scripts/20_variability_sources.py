#!/usr/bin/env python3

import os
import re
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# plot_style.py sits next to this script.
sys.path.insert(0, str(Path(__file__).resolve().parent))

from plot_style import CLASS_COLORS, SLIDE, apply

PROJECT = Path(os.environ["PROJECT"]).resolve()
VARIANTS = PROJECT / "results/analysis/19b_alleles/locus_variants.tsv"
GENOTYPES = PROJECT / "results/analysis/19b_alleles/genotypes.pkl"
OUTPUT = Path(os.environ.get(
    "OUTPUT_DIR", PROJECT / "results/analysis/20_plots"))
ISLANDS = OUTPUT / "islands.tsv"

CLASSES = ["conserved", "variable", "rare"]

# G4 types, checked in this order (Quadparser-style patterns).
G4_TYPES = [
    ("canonical", re.compile(r"(?:G{3,}[ACGTN]{1,7}){3}G{3,}")),
    ("long loop", re.compile(r"(?:G{3,}[ACGTN]{1,12}){3}G{3,}")),
    ("two-tetrad", re.compile(r"(?:G{2,}[ACGTN]{1,7}){3}G{2,}")),
]

OUTPUT.mkdir(parents=True, exist_ok=True)
apply()

v = pd.read_csv(VARIANTS, sep="\t", index_col=0)
v = v[v["class"].isin(CLASSES)]

g = pd.read_pickle(GENOTYPES)
g = g[g["locus"].isin(v.index) & g["allele"].notna()]


def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))


def g4_type(seq):
    seq = seq.upper()
    for name, pattern in G4_TYPES:
        if pattern.search(seq) or pattern.search(revcomp(seq)):
            return name
    return "other"


# Part 1: what makes a not conserved locus vary.

# Among haplotypes without the G4: is the sequence missing or changed?
absent = g[~g["passes"].astype(bool)]
deleted_share = absent.groupby("locus")["allele"].apply(lambda a: (a == "-").mean())

in_island = pd.Series(False, index=v.index)
if ISLANDS.exists():
    for _, isl in pd.read_csv(ISLANDS, sep="\t").iterrows():
        in_island |= ((v["arm_id"] == isl["arm_id"])
                      & (v["dist_tel"] >= isl["start_kb"] * 1000)
                      & (v["dist_tel"] < isl["end_kb"] * 1000))

nc = v[v["class"] != "conserved"].copy()
nc["source"] = np.select(
    [nc["in_array"] | nc["repeat_unit"],
     in_island[nc.index],
     deleted_share.reindex(nc.index).fillna(0) >= 0.5],
    ["repeat", "island", "indel"],
    "sequence change",
)

SOURCES = ["repeat", "island", "indel", "sequence change"]
src = pd.crosstab(nc["source"], nc["class"]).reindex(
    index=SOURCES, columns=["variable", "rare"], fill_value=0)
src["total"] = src.sum(axis=1)
src["share"] = src["total"] / src["total"].sum()
src.to_csv(OUTPUT / "variability_sources.tsv", sep="\t", float_format="%.3f")

print("Not conserved loci by source:")
print(src.to_string(float_format=lambda x: f"{x:.3f}"))

fig, ax = plt.subplots(figsize=SLIDE)
left = np.zeros(len(SOURCES))
for cls in ["variable", "rare"]:
    ax.barh(SOURCES, src[cls], left=left, color=CLASS_COLORS[cls], label=cls)
    left += src[cls].to_numpy()
for y, (n, s) in enumerate(zip(src["total"], src["share"])):
    ax.text(n, y, f"  {n} ({s:.0%})", va="center", fontsize=18)
ax.invert_yaxis()
ax.set_xlim(0, src["total"].max() * 1.25)
ax.set_xlabel("Not conserved G4 loci")
ax.set_title("Where the variability of G4 comes from", loc="left")
ax.legend(frameon=False, loc="lower right")
# Methods:
# 1. Variable and rare loci from step 19; low-coverage loci left out.
# 2. repeat: repeat unit or tandem array; island: inside an island from islands.tsv.
# 3. indel: most haplotypes without the G4 lack the core sequence ("-" allele).
# 4. sequence change: most haplotypes without the G4 have the core, but changed.
fig.savefig(OUTPUT / "variability_sources.png")
plt.close(fig)


# Part 2: G4 type and conservation.

# The most common allele that forms a G4 stands for the locus.
carrying = g[g["passes"].astype(bool) & (g["allele"] != "-")]
g4_seq = carrying.groupby("locus")["allele"].agg(lambda a: a.value_counts().index[0])

plain = v[~v["in_array"] & ~v["repeat_unit"]].copy()
plain["g4_type"] = g4_seq.reindex(plain.index).map(g4_type, na_action="ignore")
plain = plain.dropna(subset=["g4_type"])

TYPES = [name for name, _ in G4_TYPES] + ["other"]
typ = pd.crosstab(plain["g4_type"], plain["class"]).reindex(
    index=TYPES, columns=CLASSES, fill_value=0)
typ["n"] = typ.sum(axis=1)
frac = typ[CLASSES].div(typ["n"].replace(0, np.nan), axis=0)
out = typ.join(frac.add_suffix("_share"))
out.to_csv(OUTPUT / "g4_type_conservation.tsv", sep="\t", float_format="%.3f")

print("\nG4 type and conservation (repeats left out):")
print(out.to_string(float_format=lambda x: f"{x:.3f}"))

fig, ax = plt.subplots(figsize=SLIDE)
left = np.zeros(len(TYPES))
for cls in CLASSES:
    ax.barh(TYPES, frac[cls].fillna(0), left=left, color=CLASS_COLORS[cls], label=cls)
    left += frac[cls].fillna(0).to_numpy()
for y, n in enumerate(typ["n"]):
    ax.text(1.01, y, f"n = {n}", va="center", fontsize=18)
ax.invert_yaxis()
ax.set_xlim(0, 1)
ax.set_xlabel("Share of G4 loci")
ax.set_title("Conservation by G4 type", loc="left")
ax.legend(frameon=False, ncol=3, loc="upper left", bbox_to_anchor=(0, -0.15))
# Methods:
# 1. Classified loci from step 19; repeat units and tandem arrays left out.
# 2. Each locus represented by its most common G4-forming allele (step 19b).
# 3. Type by pattern, on either strand: canonical 4 x G3+ with loops 1-7 nt;
#    long loop: loops up to 12 nt; two-tetrad: G2+ tracts; other: none matches.
# 4. Bars: share of conserved, variable and rare loci within each type.
fig.savefig(OUTPUT / "g4_type_conservation.png")
plt.close(fig)

print(f"\nSaved: variability_sources.* and g4_type_conservation.* in {OUTPUT}")
