#!/usr/bin/env python3

import bisect
import csv
import gzip
import os
import re
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT = Path(os.environ["PROJECT"]).resolve()
SAMPLES = PROJECT / "results/hprc_g4_steps/samples"
MANIFEST = PROJECT / "metadata/hprc_v5_batch.tsv"
ALIGN = Path(os.environ.get(
    "ALIGN_DIR", PROJECT / "results/analysis/18_align"))
COHORT = Path(os.environ.get(
    "COHORT_DIR", PROJECT / "results/analysis/18_align_cohort"))
LOCI = Path(os.environ.get(
    "LOCI_DIR", PROJECT / "results/analysis/19_loci"))
OUTPUT = Path(os.environ.get(
    "OUTPUT_DIR", PROJECT / "results/analysis/19b_alleles"))

# Test runs: ARMS=chr2p:chr16p.
ARMS = [a for a in os.environ.get("ARMS", "").split(":") if a]

# Same G4Hunter settings as 05_g4hunter_v5.pbs.
WINDOW = 25
THRESHOLD = 1.2

# Bases added on each side of a locus core, so that a short
# core still gets whole G4Hunter windows.
FLANK = 12

# Haplotypes scoring here, under the threshold, are near misses.
NEAR_MISS = 1.0

# An allele this frequent counts as common.
MIN_ALLELE = 0.05

# A major allele shared by this many loci of one arm and strand
# is a repeat unit, not a single G4.
REPEAT_COPIES = 3

CS = re.compile(r":(\d+)|\*([a-z])([a-z])|\+([a-z]+)|-([a-z]+)")
RUNS = re.compile(r"G+|C+|[^GC]+")
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

OUTPUT.mkdir(parents=True, exist_ok=True)


def revcomp(s):
    return s.translate(COMP)[::-1]


def cs_blocks(cs, q, t):
    # Runs where a window base sits on a reference base.
    qs, ts, ls = [], [], []

    def add(n):
        if qs and qs[-1] + ls[-1] == q and ts[-1] + ls[-1] == t:
            ls[-1] += n
        else:
            qs.append(q)
            ts.append(t)
            ls.append(n)

    for m in CS.finditer(cs):
        if m.group(1):
            n = int(m.group(1))
            add(n)
            q += n
            t += n
        elif m.group(2):
            add(1)
            q += 1
            t += 1
        elif m.group(4):
            q += len(m.group(4))
        else:
            t += len(m.group(5))

    return qs, ts, ls


def to_query(blocks, y, side):
    qs, ts, ls = blocks
    i = bisect.bisect_right(ts, y) - 1
    if i >= 0 and y < ts[i] + ls[i]:
        return qs[i] + y - ts[i]

    # The base is deleted in this haplotype: take the nearest
    # aligned base on the inner side of the core.
    if side == "start":
        return qs[i + 1] if i + 1 < len(qs) else None
    return qs[i] + ls[i] - 1 if i >= 0 else None


@lru_cache(maxsize=4_000_000)
def g4hunter_max(seq, sign):
    # A base in a run of n G scores min(n, 4), in a run of n C
    # scores -min(n, 4), any other base 0.
    if not seq:
        return 0.0
    score = []
    for m in RUNS.finditer(seq):
        run = m.group()
        n = len(run)
        if run[0] == "G":
            score += [min(n, 4)] * n
        elif run[0] == "C":
            score += [-min(n, 4)] * n
        else:
            score += [0] * n

    s = np.asarray(score, dtype=float) * sign
    if len(s) < WINDOW:
        return round(float(s.mean()), 3)
    c = np.concatenate([[0.0], np.cumsum(s)])
    return round(float((c[WINDOW:] - c[:-WINDOW]).max() / WINDOW), 3)


loci = pd.read_csv(LOCI / "loci.tsv", sep="\t")
loci = loci[
    (loci["locus_type"] == "aligned") & (loci["class"] != "low_coverage")
].copy()
if ARMS:
    loci = loci[loci["arm_id"].isin(ARMS)]

ends = pd.read_csv(ALIGN / "chm13_ends.tsv", sep="\t")
offset = dict(zip(ends["arm_id"], ends["offset_0based"]))
paf_dir = {arm_id: ALIGN for arm_id in offset}

cohort_ref = COHORT / "reference.tsv"
if cohort_ref.is_file():
    for r in pd.read_csv(cohort_ref, sep="\t").itertuples():
        offset[r.arm_id] = 0
        paf_dir[r.arm_id] = COHORT

arms = [a for a in loci["arm_id"].unique()]
needed = set(arms)

with open(MANIFEST) as f:
    samples = [row[1] for row in csv.reader(f, delimiter="\t")]

# Windows of the needed arms, read once for all samples.
windows = {arm_id: {} for arm_id in arms}
for sample in samples:
    name, parts = None, []
    with open(SAMPLES / sample / "ends_v5/subtelomeric_100kb.fa") as f:
        for line in f:
            if line.startswith(">"):
                if name in needed:
                    windows[name][sample] = "".join(parts).upper()
                name = line[1:].strip().split("__")[-1].replace("_", "")
                parts = []
            else:
                parts.append(line.strip())
    if name in needed:
        windows[name][sample] = "".join(parts).upper()

print(f"Loci: {len(loci):,} on {len(arms)} arms")

rows = []

for arm_id in arms:
    alns = {}
    with gzip.open(paf_dir[arm_id] / f"{arm_id}.paf.gz", "rt") as f:
        for line in f:
            x = line.rstrip("\n").split("\t")
            if x[4] != "+":
                continue
            sample = x[0].rsplit("__", 1)[0]
            cs = next(t[5:] for t in x[12:] if t.startswith("cs:Z:"))
            alns.setdefault(sample, []).append((
                int(x[9]), int(x[7]), int(x[8]),
                cs_blocks(cs, int(x[2]), int(x[7])),
            ))

    for sample in alns:
        alns[sample].sort(key=lambda a: -a[0])

    off = offset[arm_id]
    lo = loci[loci["arm_id"] == arm_id]

    for locus, cs_ref, ce_ref, strand in zip(
        lo["locus"], lo["core_start"], lo["core_end"], lo["g_strand"]
    ):
        cs_t, ce_t = int(cs_ref) - off, int(ce_ref) - off
        sign = 1 if strand == "+" else -1

        for sample, sample_alns in alns.items():
            window = windows[arm_id].get(sample)
            if window is None:
                continue

            # The best alignment that spans the whole core.
            blocks = next(
                (b for _, t0, t1, b in sample_alns if t0 <= cs_t and t1 >= ce_t),
                None,
            )
            if blocks is None:
                continue

            qa = to_query(blocks, cs_t, "start")
            qb = to_query(blocks, ce_t - 1, "end")
            if qa is None or qb is None:
                continue

            if qb < qa:
                core = ""
                ext = window[max(0, qb + 1 - FLANK): qa + FLANK]
            else:
                core = window[qa:qb + 1]
                ext = window[max(0, qa - FLANK): qb + 1 + FLANK]

            rows.append((locus, sample, core, g4hunter_max(ext, sign)))

    print(f"{arm_id}: {len(lo)} loci, {len(rows):,} genotypes so far")

geno = pd.DataFrame(rows, columns=["locus", "sample_id", "core", "max_score"])
geno["locus"] = geno["locus"].astype("category")
geno["sample_id"] = geno["sample_id"].astype("category")

strand = loci.set_index("locus")["g_strand"]
minus = geno["locus"].map(strand).astype(str) == "-"

# Alleles are written on the G-rich strand, so that every G4
# reads as G runs whichever strand it is on.
geno["allele"] = geno["core"]
geno.loc[minus, "allele"] = geno.loc[minus, "core"].map(revcomp)

# A haplotype with the whole core deleted gets the allele "-".
geno.loc[geno["allele"] == "", "allele"] = "-"
geno["passes"] = geno["max_score"] >= THRESHOLD
geno = geno.drop(columns=["core"])
geno.to_pickle(OUTPUT / "genotypes.pkl")

n_seq = geno.groupby("locus", observed=True).size().rename("n_seq")

alleles = (
    geno.groupby(["locus", "allele"], observed=True)
    .agg(
        n_hap=("sample_id", "size"),
        g4_share=("passes", "mean"),
        median_score=("max_score", "median"),
    )
    .reset_index()
)
alleles["freq"] = (alleles["n_hap"] / alleles["locus"].map(n_seq)).round(4)
alleles["length"] = alleles["allele"].str.len()
alleles = alleles.sort_values(["locus", "n_hap"], ascending=[True, False])

major = alleles.groupby("locus", observed=True).head(1).set_index("locus")

var = pd.DataFrame({
    "n_seq": n_seq,
    "n_alleles": alleles.groupby("locus", observed=True).size(),
    "n_common": alleles[alleles["freq"] >= MIN_ALLELE]
    .groupby("locus", observed=True).size(),
    "major_allele": major["allele"],
    "major_freq": major["freq"],
    "g4_share": geno.groupby("locus", observed=True)["passes"].mean().round(4),
    "near_miss": geno.groupby("locus", observed=True)["max_score"].apply(
        lambda s: ((s >= NEAR_MISS) & (s < THRESHOLD)).mean()).round(4),
})
var["n_common"] = var["n_common"].fillna(0).astype(int)

var = loci.set_index("locus")[[
    "arm_id", "ref_system", "g_strand", "core_start", "core_end",
    "dist_tel", "in_array", "n_present", "n_covered", "frequency", "class",
]].join(var, how="inner")

copies = var.groupby(
    ["arm_id", "g_strand", "major_allele"])["n_seq"].transform("size")
var["repeat_copies"] = copies
var["repeat_unit"] = (copies >= REPEAT_COPIES) & (var["major_allele"] != "-")

var.to_csv(OUTPUT / "locus_variants.tsv", sep="\t")
alleles.merge(
    var[["arm_id", "dist_tel", "class", "repeat_unit"]],
    left_on="locus", right_index=True,
).to_csv(OUTPUT / "alleles.tsv", sep="\t", index=False)

plain = var[~var["in_array"] & ~var["repeat_unit"]]

print(f"\nGenotypes: {len(geno):,}")
print(f"Haplotypes with a sequence per locus, median: {var['n_seq'].median():.0f}")
print(f"Repeat-unit loci: {var['repeat_unit'].sum():,}; in arrays: {var['in_array'].sum():,}")

print("\nCommon alleles per locus (>= 5 %), repeats and arrays apart:")
print(pd.crosstab(plain["class"], plain["n_common"].clip(upper=3)).to_string())

# Called frequency comes from G4Hunter's own calls; g4_share from
# rescoring every haplotype's sequence at the locus.
print("\nCalled frequency vs rescored G4 share:")
diff = (plain["frequency"] - plain["g4_share"]).abs()
print(f"  median absolute difference: {diff.median():.3f}")
print(f"  correlation: {plain['frequency'].corr(plain['g4_share']):.3f}")
rescored = np.select(
    [plain["g4_share"] >= 0.95, plain["g4_share"] < 0.05],
    ["conserved", "rare"], default="variable")
print(pd.crosstab(plain["class"], rescored,
                  rownames=["called"], colnames=["rescored"]).to_string())
print(f"  near misses (score {NEAR_MISS}-{THRESHOLD}) at variable loci: "
      f"{plain.loc[plain['class'] == 'variable', 'near_miss'].mean():.1%}")

print("\nRepeat-unit loci by arm:")
print(var[var["repeat_unit"]].groupby("arm_id").size()
      .sort_values(ascending=False).head(10).to_string())

# Loci where two common alleles differ, the shape of the
# GGGT 90 % / GGGA 10 % example.
common = alleles[alleles["freq"] >= 0.10].merge(
    plain[["arm_id", "dist_tel", "n_seq"]],
    left_on="locus", right_index=True,
)
two = common.groupby("locus").filter(lambda g: len(g) == 2)
print(f"\nLoci with two alleles of >= 10 %: {two['locus'].nunique():,}")

flip = two.groupby("locus").filter(
    lambda g: (g["g4_share"] >= 0.5).sum() == 1)
print(f"  of which one allele forms a G4 and the other does not: "
      f"{flip['locus'].nunique():,}")


def show(df, n):
    top = df.drop_duplicates("locus").nlargest(n, "n_seq")["locus"]
    for locus in top:
        g = df[df["locus"] == locus]
        first = g.iloc[0]
        print(f"  {locus} {first['arm_id']} {first['dist_tel']:.0f} bp "
              f"from telomere, n = {first['n_seq']}")
        for r in g.itertuples():
            print(f"    {r.freq:6.1%}  G4 {r.g4_share:4.0%}  "
                  f"{r.allele[:70]}")


print("\nExamples, two common alleles:")
show(two, 8)
print("\nExamples, a variant that switches the G4 on or off:")
show(flip, 8)

print(f"\nSaved: {OUTPUT}")
