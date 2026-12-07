#!/usr/bin/env python3

import bisect
import gzip
import os
import re
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

PROJECT = Path(os.environ["PROJECT"]).resolve()
ALIGN = Path(os.environ.get(
    "ALIGN_DIR", PROJECT / "results/analysis/18_align"))
COHORT = Path(os.environ.get(
    "COHORT_DIR", PROJECT / "results/analysis/18_align_cohort"))
OUTPUT = Path(os.environ.get(
    "OUTPUT_DIR", PROJECT / "results/analysis/18_lift"))
REGIONS = PROJECT / "results/analysis/17_overview/g4_regions.pkl"
REF = PROJECT / "chm13v2.0.fa"

# Test runs lift only the windows present in ALIGN_DIR.
TEST = os.environ.get("TEST", "0") == "1"

# Same telomere rule as extract_ends_v5.py, so that CHM13
# and the assemblies are cut the same way.
TEL_SCAN = 20000
TEL_BIN = 100
TEL_MIN_DENSITY = 0.15

# Short cs tags: match run, substitution, insertion, deletion.
CS = re.compile(r":(\d+)|\*([a-z])([a-z])|\+([a-z]+)|-([a-z]+)")

# G4Hunter merges a telomeric array into one long region, which
# no single alignment holds, so it is also caught by sequence.
TEL_HEXAMER = re.compile("(?=(TTAGGG|CCCTAA))")
TEL_MIN_FRACTION = 0.5

OUTPUT.mkdir(parents=True, exist_ok=True)


def chm13_telomere(fa, chrom, side):
    length = fa.get_reference_length(chrom)

    # Scan from the chromosome end inward, as for the assemblies.
    if side == "p":
        seq = fa.fetch(chrom, 0, TEL_SCAN).upper()
        motif = "CCCTAA"
    else:
        seq = fa.fetch(chrom, length - TEL_SCAN, length).upper()[::-1]
        motif = "GGGATT"

    mask = bytearray(len(seq))
    start = 0
    while True:
        p = seq.find(motif, start)
        if p < 0:
            break
        mask[p:p+6] = b"\x01" * 6
        start = p + 1

    last, low = -1, 0
    for i in range(0, len(seq) - TEL_BIN + 1, TEL_BIN):
        if sum(mask[i:i+TEL_BIN]) / TEL_BIN >= TEL_MIN_DENSITY:
            last, low = i // TEL_BIN, 0
        else:
            low += 1
            if low >= 2:
                break

    tel = (last + 1) * TEL_BIN
    return (0, tel) if side == "p" else (length - tel, length)


def cs_blocks(cs, q, t):
    # Runs where a window base sits on a CHM13 base.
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


def lift(aln, x):
    qs, ts, ls = aln["blocks"]
    i = bisect.bisect_right(qs, x) - 1
    if i >= 0 and x < qs[i] + ls[i]:
        return ts[i] + x - qs[i]
    return None


def anchor(aln, x):
    # For a base inside an insertion, the CHM13 base right after
    # the last aligned one, so that one insertion shares one anchor.
    qs, ts, ls = aln["blocks"]
    i = bisect.bisect_right(qs, x) - 1
    if i < 0:
        return None
    if x < qs[i] + ls[i]:
        return ts[i] + x - qs[i]
    return ts[i] + ls[i]


def telomeric_fraction(seq):
    if not seq:
        return 0.0
    hits = len(TEL_HEXAMER.findall(seq.upper()))
    return min(1.0, hits * 6 / len(seq))


ends = pd.read_csv(ALIGN / "chm13_ends.tsv", sep="\t")
offset = dict(zip(ends["arm_id"], ends["offset_0based"]))

fa = pysam.FastaFile(str(REF))
telomeres = []
for arm_id in ends["arm_id"]:
    chrom, side = arm_id[:-1], arm_id[-1]
    a, b = chm13_telomere(fa, chrom, side)
    telomeres.append((arm_id, chrom, a, b, b - a))

telomeres = pd.DataFrame(
    telomeres,
    columns=["arm_id", "chrom", "tel_start", "tel_end", "tel_bp"],
)
telomeres.to_csv(OUTPUT / "chm13_telomeres.tsv", sep="\t", index=False)
tel = {r.arm_id: (r.tel_start, r.tel_end) for r in telomeres.itertuples()}

# Arms where CHM13 holds a minority version use a cohort
# haplotype as reference; positions there are in its window.
system = {arm_id: "CHM13" for arm_id in ends["arm_id"]}
cohort_ref = COHORT / "reference.tsv"

if cohort_ref.is_file():
    refs = pd.read_csv(cohort_ref, sep="\t")
    for r in refs.itertuples():
        system[r.arm_id] = r.reference_window.rsplit("__", 1)[0]
        offset[r.arm_id] = 0
        tel[r.arm_id] = (0, 0)
    print("Cohort references:")
    print(refs.to_string(index=False))

pafs = [
    p for p in sorted(ALIGN.glob("*.paf.gz"))
    if system.get(p.name.split(".")[0]) == "CHM13"
]
pafs += sorted(COHORT.glob("*.paf.gz")) if cohort_ref.is_file() else []

alignments = {}
blocks_out = []
skipped = Counter()

for paf in pafs:
    with gzip.open(paf, "rt") as f:
        for line in f:
            x = line.rstrip("\n").split("\t")
            sample, arm = x[0].rsplit("__", 1)
            arm_id = arm.replace("_", "")

            # Windows are already in CHM13 orientation, so a minus
            # hit is an inversion and is left out of lifting.
            if x[4] != "+":
                skipped["minus_strand"] += 1
                continue

            cs = next(t[5:] for t in x[12:] if t.startswith("cs:Z:"))
            q0, q1 = int(x[2]), int(x[3])
            t0, t1 = int(x[7]), int(x[8])

            alignments.setdefault((sample, arm_id), []).append(dict(
                q0=q0, q1=q1, matches=int(x[9]),
                blocks=cs_blocks(cs, q0, t0),
            ))

            blocks_out.append((
                sample, arm_id, system[arm_id], q0, q1,
                offset[arm_id] + t0, offset[arm_id] + t1,
                int(x[9]), int(x[10]), int(x[11]),
            ))

for alns in alignments.values():
    alns.sort(key=lambda a: -a["matches"])

pd.DataFrame(blocks_out, columns=[
    "sample_id", "arm_id", "ref_system", "q_start", "q_end",
    "ref_start", "ref_end", "matches", "aln_len", "mapq",
]).to_csv(OUTPUT / "aligned_blocks.tsv", sep="\t", index=False)

print(f"Windows aligned: {len(alignments)}")
print(f"Alignments: {len(blocks_out)}, skipped: {dict(skipped)}")

regions = pd.read_pickle(REGIONS)

if TEST:
    keys = pd.Series(list(zip(
        regions["sample_id"].astype(str), regions["arm_id"].astype(str))))
    regions = regions[keys.isin(list(alignments)).to_numpy()].copy()

n = len(regions)
ref_start = np.full(n, -1, dtype=np.int64)
ref_end = np.full(n, -1, dtype=np.int64)
ref_anchor = np.full(n, -1, dtype=np.int64)
status = np.full(n, "no_alignment", dtype=object)

pos = {k: i for i, k in enumerate(regions.index)}
groups = regions.groupby(["sample_id", "arm_id"], observed=True)

for (sample, arm_id), g in groups:
    alns = alignments.get((sample, arm_id))
    if not alns:
        continue

    off = offset[arm_id]

    for idx, s, e in zip(
        g.index, g["subtel_start_0based"], g["subtel_end_exclusive"]
    ):
        i = pos[idx]
        status[i] = "unaligned"

        # Best alignment that holds the whole G4 and lifts both ends.
        for aln in alns:
            if aln["q0"] <= s and e <= aln["q1"]:
                a, b = lift(aln, s), lift(aln, e - 1)
                if a is not None and b is not None and b >= a:
                    ref_start[i] = off + a
                    ref_end[i] = off + b + 1
                    ref_anchor[i] = off + a
                    status[i] = "lifted"
                    break
        else:
            if any(
                lift(aln, s) is not None or lift(aln, e - 1) is not None
                for aln in alns
            ):
                status[i] = "partial"

            for aln in alns:
                for x in (s, e - 1):
                    if aln["q0"] <= x < aln["q1"]:
                        a = anchor(aln, x)
                        if a is not None:
                            ref_anchor[i] = off + a
                            break
                if ref_anchor[i] >= 0:
                    break

# CHM13 positions are on the chromosome; cohort positions are
# in the reference haplotype's window.
regions["ref_system"] = (
    regions["arm_id"].astype(str).map(system).astype("category")
)
regions["ref_start"] = ref_start
regions["ref_end"] = ref_end
regions["ref_anchor"] = ref_anchor
regions["lift_status"] = pd.Categorical(status)
regions["length"] = (
    regions["subtel_end_exclusive"] - regions["subtel_start_0based"]
)
regions["telomeric_fraction"] = (
    regions["sequence"].map(telomeric_fraction).round(3)
)

tel_a = regions["arm_id"].astype(str).map(lambda a: tel[a][0])
tel_b = regions["arm_id"].astype(str).map(lambda a: tel[a][1])
regions["in_chm13_telomere"] = (
    (regions["lift_status"] == "lifted")
    & (regions["ref_start"] < tel_b)
    & (regions["ref_end"] > tel_a)
)
regions["telomeric"] = (
    regions["in_chm13_telomere"]
    | (regions["telomeric_fraction"] >= TEL_MIN_FRACTION)
)

regions.to_pickle(OUTPUT / "g4_lifted.pkl")

print("\nCHM13 telomeres (bp):")
print(telomeres.set_index("arm_id")["tel_bp"].to_string())

print("\nLift status:")
print(regions["lift_status"].value_counts().to_string())
print(f"\nLifted into CHM13 telomere: {regions['in_chm13_telomere'].sum():,}")
print(f"Telomeric by sequence: {(regions['telomeric_fraction'] >= TEL_MIN_FRACTION).sum():,}")
print(f"Telomeric in total: {regions['telomeric'].sum():,}")
print(f"Not lifted but anchored: {((regions['lift_status'] != 'lifted') & (regions['ref_anchor'] >= 0)).sum():,}")

print("\nG4 region length (bp):")
print(regions.groupby("telomeric")["length"].describe().round(0).to_string())

by_arm = (
    regions.groupby("arm_id", observed=True)
    .agg(
        reference=("ref_system", "first"),
        lifted=("lift_status", lambda s: (s == "lifted").mean()),
    )
    .round(3)
    .sort_values("lifted")
)
print("\nFraction lifted per arm:")
print(by_arm.to_string())

print(f"\nSaved: {OUTPUT}")
