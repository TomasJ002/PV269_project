#!/usr/bin/env python3

import os
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT = Path(os.environ["PROJECT"]).resolve()
LIFT = Path(os.environ.get(
    "LIFT_DIR", PROJECT / "results/analysis/18_lift"))
OUTPUT = Path(os.environ.get(
    "OUTPUT_DIR", PROJECT / "results/analysis/19_loci"))

# Share of covered haplotypes that carry a G4 at a locus.
CONSERVED = 0.95
RARE = 0.05

# Loci seen by fewer haplotypes are left unclassified.
MIN_COVERED = 50

# A haplotype covers a locus when its alignment spans this many
# bases on each side of the locus midpoint.
COVER_FLANK = 10

# Alignment blocks of one haplotype this close are joined: the
# reference sequence between them is deleted in that haplotype,
# so a G4 there is absent, not unknown.
MAX_DELETION = 20_000

# One insertion is anchored a few bases apart in different
# haplotypes, mostly inside repeats.
ANCHOR_TOLERANCE = 50

# Overlapping G4 chained over more than this are a tandem array,
# whose repeat units are not homologous between haplotypes.
ARRAY_SPAN = 1_000

# A G4 lifted across a deletion in its alignment is stretched on
# the reference; one stretched by more than this has no position.
MAX_STRETCH = 500

ARM_ORDER = [
    f"chr{c}{a}"
    for c in [*range(1, 23), "X"]
    for a in "pq"
]

OUTPUT.mkdir(parents=True, exist_ok=True)

g4 = pd.read_pickle(LIFT / "g4_lifted.pkl")
blocks = pd.read_csv(LIFT / "aligned_blocks.tsv", sep="\t")

n_all = len(g4)
g4 = g4[~g4["telomeric"]].copy()
for col in ("sample_id", "arm_id", "g_strand", "ref_system"):
    g4[col] = g4[col].astype(str)

lifted = g4["lift_status"] == "lifted"
stretched = lifted & (
    (g4["ref_end"] - g4["ref_start"]) - g4["length"] > MAX_STRETCH
)
lifted &= ~stretched
inserted = ~lifted & (g4["ref_anchor"] >= 0) & ~stretched

print(f"G4 regions: {n_all:,}")
print(f"Telomeric, left out: {n_all - len(g4):,}")
print(f"Stretched over a deletion, left out: {stretched.sum():,}")
print(f"Lifted: {lifted.sum():,}")
print(f"In insertions, with anchor: {inserted.sum():,}")
print(f"No position, left out: {(~lifted & ~inserted & ~stretched).sum():,}")

# Overlapping G4 on one arm and strand form a chain. A chain is
# cut into loci where a G4 stops overlapping, or where a second
# G4 of the same haplotype starts the next repeat unit.
pos = g4[lifted].sort_values(
    ["arm_id", "g_strand", "ref_start", "ref_end"]).copy()

key = (pos["arm_id"] + pos["g_strand"]).to_numpy()
start = pos["ref_start"].to_numpy()
end = pos["ref_end"].to_numpy()
sample = pos["sample_id"].to_numpy()

locus = np.empty(len(pos), dtype=np.int64)
chain = np.empty(len(pos), dtype=np.int64)
lid = cid = -1
prev_key = None
chain_end = locus_end = 0
seen = set()

for i in range(len(pos)):
    if key[i] != prev_key or start[i] >= chain_end:
        cid += 1
        lid += 1
        chain_end = locus_end = end[i]
        seen = {sample[i]}
        prev_key = key[i]
    else:
        chain_end = max(chain_end, end[i])
        if start[i] >= locus_end or sample[i] in seen:
            lid += 1
            locus_end = end[i]
            seen = {sample[i]}
        else:
            locus_end = max(locus_end, end[i])
            seen.add(sample[i])
    locus[i] = lid
    chain[i] = cid

pos["locus"] = "L" + (locus + 1).astype(str)
pos["locus_type"] = "aligned"

chain_span = (
    pd.Series(end).groupby(chain).max()
    - pd.Series(start).groupby(chain).min()
)
pos["chain_span"] = chain_span.reindex(chain).to_numpy()

ins = g4[inserted].sort_values(["arm_id", "g_strand", "ref_anchor"]).copy()
k = (ins["arm_id"] + ins["g_strand"]).to_numpy()
a = ins["ref_anchor"].to_numpy()
new = np.ones(len(a), dtype=bool)
new[1:] = (k[1:] != k[:-1]) | (np.diff(a) > ANCHOR_TOLERANCE)
ins["locus"] = "I" + np.cumsum(new).astype(str)
ins["locus_type"] = "insertion"
ins["chain_span"] = 0

members = pd.concat([pos, ins])

loci = members.groupby("locus").agg(
    arm_id=("arm_id", "first"),
    ref_system=("ref_system", "first"),
    g_strand=("g_strand", "first"),
    locus_type=("locus_type", "first"),
    ref_start=("ref_start", "min"),
    ref_end=("ref_end", "max"),
    anchor_min=("ref_anchor", "min"),
    anchor_max=("ref_anchor", "max"),
    chain_span=("chain_span", "max"),
    dist_tel=("dist_tel_near", "median"),
    n_g4=("sample_id", "size"),
    n_present=("sample_id", "nunique"),
    median_abs_score=("g4_score", lambda s: s.abs().median()),
)

loci["in_array"] = loci["chain_span"] > ARRAY_SPAN

core = (
    pos.groupby("locus")
    .agg(core_start=("ref_start", "median"), core_end=("ref_end", "median"))
    .round()
    .astype(np.int64)
)
loci = loci.join(core)
loci["n_called"] = loci["n_present"]

# A haplotype carries the G4 of a locus when any of its lifted G4
# overlaps the locus core. G4Hunter merges close G4 into one
# region in some haplotypes and not in others, so the assignment
# of G4 to loci alone would read merged ones as absent.
present = loci["n_present"].copy()
aligned_loci = loci[loci["locus_type"] == "aligned"]

for (arm_id, strand), grp in pos.groupby(["arm_id", "g_strand"], sort=False):
    st = grp["ref_start"].to_numpy()
    en = grp["ref_end"].to_numpy()
    sm = grp["sample_id"].to_numpy()
    longest = int((en - st).max())

    lo = aligned_loci[
        (aligned_loci["arm_id"] == arm_id)
        & (aligned_loci["g_strand"] == strand)
    ]
    left = np.searchsorted(st, lo["core_start"].to_numpy() - longest)
    right = np.searchsorted(st, lo["core_end"].to_numpy())

    for idx, cs, l, r in zip(lo.index, lo["core_start"], left, right):
        hit = en[l:r] > cs
        present[idx] = len(set(sm[l:r][hit]))

loci["n_present"] = present

is_ins = loci["locus_type"] == "insertion"
mid = (loci["ref_start"] + loci["ref_end"]) // 2
loci["cov_start"] = np.where(is_ins, loci["anchor_min"] - 1, mid - COVER_FLANK)
loci["cov_end"] = np.where(is_ins, loci["anchor_max"] + 1, mid + COVER_FLANK)

# One haplotype's blocks are merged first, so that at most one
# merged block can hold a locus and a plain sum counts haplotypes.
merged = []
blocks = blocks.sort_values(["arm_id", "sample_id", "ref_start"])

for (arm_id, smp), b in blocks.groupby(["arm_id", "sample_id"]):
    s0 = e0 = None
    for s, e in zip(b["ref_start"], b["ref_end"]):
        if s0 is None:
            s0, e0 = s, e
        elif s <= e0 + MAX_DELETION:
            e0 = max(e0, e)
        else:
            merged.append((arm_id, s0, e0))
            s0, e0 = s, e
    merged.append((arm_id, s0, e0))

merged = pd.DataFrame(merged, columns=["arm_id", "s", "e"])

n_covered = pd.Series(0, index=loci.index, dtype=np.int64)

for arm_id, lo in loci.groupby("arm_id"):
    m = merged[merged["arm_id"] == arm_id]
    if m.empty:
        continue
    inside = (
        (m["s"].to_numpy()[None, :] <= lo["cov_start"].to_numpy()[:, None])
        & (m["e"].to_numpy()[None, :] >= lo["cov_end"].to_numpy()[:, None])
    )
    n_covered[lo.index] = inside.sum(axis=1)

loci["n_covered"] = n_covered

# A haplotype with the G4 has data there even if no single block
# spans the whole locus midpoint window.
over = (loci["n_present"] > loci["n_covered"]).sum()
loci["n_covered"] = np.maximum(loci["n_covered"], loci["n_present"])

loci["frequency"] = (loci["n_present"] / loci["n_covered"]).round(4)
loci["class"] = np.select(
    [
        loci["n_covered"] < MIN_COVERED,
        loci["frequency"] >= CONSERVED,
        loci["frequency"] < RARE,
    ],
    ["low_coverage", "conserved", "rare"],
    default="variable",
)

loci["arm_id"] = pd.Categorical(loci["arm_id"], ARM_ORDER, ordered=True)
loci = loci.sort_values(["arm_id", "locus_type", "ref_start", "anchor_min"])
loci.drop(columns=["cov_start", "cov_end"]).to_csv(
    OUTPUT / "loci.tsv", sep="\t")

members.drop(columns=["locus_type"]).to_pickle(OUTPUT / "g4_loci.pkl")

aligned = loci["locus_type"] == "aligned"
span = loci.loc[aligned, "ref_end"] - loci.loc[aligned, "ref_start"]

print(f"\nLoci: {len(loci):,}")
print(loci["locus_type"].value_counts().to_string())
print(f"Loci with more haplotypes present than covered: {over:,}")
print(f"Loci in tandem arrays: {loci['in_array'].sum():,}, "
      f"holding {loci.loc[loci['in_array'], 'n_g4'].sum():,} G4")

print("\nAligned locus span (bp):")
print(span.describe().round(0).to_string())
print(f"Loci holding more than one G4 of a haplotype: "
      f"{(loci['n_g4'] > loci['n_present']).mean():.1%}")

print("\nClass by locus type, arrays apart:")
kind = np.where(loci["in_array"], "array", loci["locus_type"])
print(pd.crosstab(kind, loci["class"]).to_string())

plain = loci[~loci["in_array"]]
by_arm = (
    pd.crosstab(plain["arm_id"], plain["class"], dropna=False)
    .reindex(columns=["conserved", "variable", "rare", "low_coverage"],
             fill_value=0)
)
by_arm["loci"] = by_arm.sum(axis=1)
classified = by_arm[["conserved", "variable", "rare"]].sum(axis=1)
by_arm["conserved_share"] = (by_arm["conserved"] / classified).round(3)
by_arm["arrays"] = loci[loci["in_array"]].groupby(
    "arm_id", observed=False).size().reindex(by_arm.index, fill_value=0)

print("\nClass by arm, arrays apart:")
print(by_arm.to_string())

print(f"\nSaved: {OUTPUT}")
