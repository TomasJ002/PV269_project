#!/usr/bin/env python3

import os
from pathlib import Path

import pandas as pd

PROJECT = Path(os.environ["PROJECT"]).resolve()
COHORT = PROJECT / "results/hprc_g4_steps/cohort_v5"
OUTPUT = PROJECT / "results/analysis/17_overview"

WINDOW = 100_000

# Arm order used in all tables and plots: chr1p, chr1q, ..., chrXq.
ARM_ORDER = [
    f"chr{c}{a}"
    for c in [*range(1, 23), "X"]
    for a in "pq"
]

OUTPUT.mkdir(parents=True, exist_ok=True)

arms = pd.read_csv(COHORT / "g4_by_arm.tsv", sep="\t")
arms["arm_id"] = arms["ref_chrom"] + arms["arm"]

# Sample IDs look like HG00097_hap1_hprc_r2_v1.0.1_<hash>.
arms["individual"] = arms["sample_id"].str.split("_").str[0]
arms["haplotype"] = arms["sample_id"].str.split("_").str[1]

dup = arms.duplicated(["sample_id", "arm_id"]).sum()
if dup:
    raise SystemExit(f"Duplicate arms: {dup}")

n_hap = arms["sample_id"].nunique()

summary = (
    arms.groupby("arm_id")
    .agg(
        n_haplotypes=("sample_id", "nunique"),
        g4_median=("g4_per_100kb", "median"),
        g4_q1=("g4_per_100kb", lambda x: x.quantile(0.25)),
        g4_q3=("g4_per_100kb", lambda x: x.quantile(0.75)),
        g4_min=("g4_per_100kb", "min"),
        g4_max=("g4_per_100kb", "max"),
        telomere_median_bp=("telomere_bp", "median"),
    )
    .reindex(ARM_ORDER)
)

summary["n_haplotypes"] = summary["n_haplotypes"].fillna(0).astype(int)
summary["fraction"] = (summary["n_haplotypes"] / n_hap).round(3)
summary.to_csv(OUTPUT / "arm_summary.tsv", sep="\t")

haplotype_types = (
    arms.drop_duplicates("sample_id")["haplotype"]
    .value_counts()
    .to_dict()
)

print(f"Haplotypes: {n_hap}")
print(f"Individuals: {arms['individual'].nunique()}")
print(f"Haplotype types: {haplotype_types}")
print(summary.to_string())

columns = [
    "sample_id", "ref_chrom", "arm",
    "subtel_start_0based", "subtel_end_exclusive",
    "g4_score", "n_windows", "sequence",
]

regions = pd.read_csv(
    COHORT / "g4_regions.tsv",
    sep="\t",
    usecols=columns,
    dtype={
        "sample_id": "category",
        "ref_chrom": "category",
        "arm": "category",
    },
)

regions["arm_id"] = (
    regions["ref_chrom"].astype(str) + regions["arm"].astype(str)
).astype("category")

# Windows are in CHM13 orientation, so the p window starts
# at the telomere and the q window ends at it.
is_p = regions["arm"] == "p"
s = regions["subtel_start_0based"]
e = regions["subtel_end_exclusive"]

regions["dist_tel_near"] = s.where(is_p, WINDOW - e)
regions["dist_tel_far"] = e.where(is_p, WINDOW - s)

# Positive score means the G-rich strand is CHM13 forward.
regions["g_strand"] = (
    (regions["g4_score"] > 0)
    .map({True: "+", False: "-"})
    .astype("category")
)

for col in ("dist_tel_near", "dist_tel_far"):
    if not regions[col].between(0, WINDOW).all():
        raise SystemExit(f"{col} outside the window")

counts = (
    regions.groupby(["sample_id", "arm_id"], observed=True)
    .size()
    .rename("n_regions")
)

check = (
    arms.set_index(["sample_id", "arm_id"])["g4_count"]
    .to_frame()
    .join(counts)
)

mismatch = (check["g4_count"] != check["n_regions"]).sum()
print(f"Arms with G4 count mismatch: {mismatch}")

# Parquet loads in seconds; fall back to pickle without pyarrow.
try:
    regions.to_parquet(OUTPUT / "g4_regions.parquet", index=False)
    print("Saved: g4_regions.parquet")
except ImportError:
    regions.to_pickle(OUTPUT / "g4_regions.pkl")
    print("pyarrow missing, saved: g4_regions.pkl")

print(f"G4 regions: {len(regions):,}")