#!/usr/bin/env python3

import csv
import json
import os
import tempfile
from collections import Counter
from pathlib import Path

PROJECT = Path(os.environ["PROJECT"]).resolve()
ROOT = PROJECT / "results/hprc_g4_steps"
SAMPLES = ROOT / "samples"
MANIFEST = PROJECT / "metadata/hprc_v5_batch.tsv"
OUTPUT = ROOT / "cohort_v5"

ARM_COLUMNS = [
    "sample_id", "ref_chrom", "arm", "length_bp",
    "g4_count", "g4_per_100kb", "telomere_bp",
    "boundary_status",
]

REGION_COLUMNS = [
    "sample_id", "fasta_id", "ref_chrom", "arm",
    "query_contig", "assembly_start_0based",
    "assembly_end_exclusive", "subtel_start_0based",
    "subtel_end_exclusive", "strand_on_assembly",
    "g4_score", "n_windows", "sequence",
    "boundary_status",
]

SAMPLE_COLUMNS = [
    "sample_id", "inventory_index", "assembly",
    "qc_done", "alignment_done", "ends_done",
    "g4_done", "validation", "assessed_arms",
    "total_g4",
]

with MANIFEST.open(newline="") as f:
    rows = list(csv.reader(f, delimiter="\t"))

if len(rows) != 460:
    raise SystemExit(
        f"Expected 460 assemblies, found {len(rows)}"
    )

samples_seen = set()

for idx, sample, assembly in rows:
    if sample in samples_seen:
        raise SystemExit(f"Duplicate sample: {sample}")
    samples_seen.add(sample)

    base = SAMPLES / sample

    for stage in ("qc", "alignment", "ends_v5", "g4_v5"):
        if not (base / stage / ".done").is_file():
            raise SystemExit(
                f"Missing {stage}/.done for {sample}"
            )

    report = base / "validation_v5/validation_summary.json"
    if not report.is_file():
        raise SystemExit(f"Missing validation: {sample}")

    data = json.loads(report.read_text())

    if data.get("status") != "PASS":
        raise SystemExit(
            f"Validation not PASS: {sample}"
        )

if OUTPUT.exists() and any(OUTPUT.iterdir()):
    raise SystemExit(
        f"Output directory is not empty: {OUTPUT}. "
        "Refusing to overwrite an existing analysis."
    )

tmp = Path(tempfile.mkdtemp(
    prefix=".cohort_v5_build_",
    dir=ROOT,
))

total_arms = 0
total_regions = 0
total_zero_g4_arms = 0
total_telomere_bp = 0
boundary_statuses = Counter()
per_chrom = Counter()
per_arm_type = Counter()
sample_totals = []

print("Aggregating 460 validated assemblies...", flush=True)

try:
    with (
        (tmp / "sample_status.tsv").open("w", newline="") as fs,
        (tmp / "g4_by_arm.tsv").open("w", newline="") as fa,
        (tmp / "g4_regions.tsv").open("w", newline="") as fr,
    ):
        sample_writer = csv.DictWriter(
            fs, fieldnames=SAMPLE_COLUMNS,
            delimiter="\t", lineterminator="\n",
        )
        arm_writer = csv.DictWriter(
            fa, fieldnames=ARM_COLUMNS,
            delimiter="\t", lineterminator="\n",
        )
        region_writer = csv.DictWriter(
            fr, fieldnames=REGION_COLUMNS,
            delimiter="\t", lineterminator="\n",
        )

        sample_writer.writeheader()
        arm_writer.writeheader()
        region_writer.writeheader()

        for number, (idx, sample, assembly) in enumerate(rows, 1):
            base = SAMPLES / sample
            report = json.loads(
                (base / "validation_v5/validation_summary.json").read_text()
            )

            arms_path = base / "g4_v5/g4_arms.tsv"
            regions_path = base / "g4_v5/g4_regions.tsv"

            with arms_path.open(newline="") as f:
                reader = csv.DictReader(f, delimiter="\t")
                if reader.fieldnames != ARM_COLUMNS:
                    raise ValueError(
                        f"Unexpected arm columns: {sample}"
                    )
                arms = list(reader)

            arm_counts = {}
            sample_g4 = 0

            for arm in arms:
                if arm["sample_id"] != sample:
                    raise ValueError(f"Arm sample mismatch: {sample}")

                key = (arm["ref_chrom"], arm["arm"])
                if key in arm_counts:
                    raise ValueError(f"Duplicate arm: {sample} {key}")

                count = int(arm["g4_count"])
                length = int(arm["length_bp"])

                if count < 0 or length <= 0:
                    raise ValueError(f"Invalid arm: {sample} {key}")

                observed_density = float(arm["g4_per_100kb"])
                expected_density = count * 100000 / length
                if abs(observed_density - expected_density) > 0.01:
                    raise ValueError(
                        f"G4 density mismatch: {sample} {key}"
                    )

                arm_counts[key] = count
                sample_g4 += count
                total_arms += 1
                total_zero_g4_arms += (count == 0)
                total_telomere_bp += int(arm["telomere_bp"])
                boundary_statuses[arm["boundary_status"]] += 1
                per_chrom[arm["ref_chrom"]] += 1
                per_arm_type[arm["arm"]] += 1

                arm_writer.writerow(arm)

            actual_counts = Counter()
            actual_regions = 0

            with regions_path.open(newline="") as f:
                reader = csv.DictReader(f, delimiter="\t")
                if reader.fieldnames != REGION_COLUMNS:
                    raise ValueError(
                        f"Unexpected region columns: {sample}"
                    )

                for region in reader:
                    if region["sample_id"] != sample:
                        raise ValueError(
                            f"Region sample mismatch: {sample}"
                        )

                    key = (region["ref_chrom"], region["arm"])
                    if key not in arm_counts:
                        raise ValueError(
                            f"G4 on unassessed arm: {sample} {key}"
                        )

                    actual_counts[key] += 1
                    actual_regions += 1
                    region_writer.writerow(region)

            for key, expected_count in arm_counts.items():
                if actual_counts[key] != expected_count:
                    raise ValueError(
                        f"G4 count mismatch: {sample} {key}: "
                        f"arms={expected_count}, "
                        f"regions={actual_counts[key]}"
                    )

            if actual_regions != sample_g4:
                raise ValueError(
                    f"Sample G4 count mismatch: {sample}"
                )

            if report.get("extracted_arms") != len(arms):
                raise ValueError(
                    f"Extracted arm mismatch: {sample}"
                )

            if report.get("g4_regions") != actual_regions:
                raise ValueError(
                    f"Validation G4 count mismatch: {sample}"
                )

            total_regions += actual_regions
            sample_totals.append(sample_g4)

            sample_writer.writerow({
                "sample_id": sample,
                "inventory_index": idx,
                "assembly": assembly,
                "qc_done": True,
                "alignment_done": True,
                "ends_done": True,
                "g4_done": True,
                "validation": "PASS",
                "assessed_arms": len(arms),
                "total_g4": sample_g4,
            })

            if number % 25 == 0 or number == len(rows):
                print(
                    f"Processed {number}/{len(rows)} assemblies",
                    flush=True,
                )

    summary = {
        "pipeline": "HPRC_R2_V5",
        "total_assemblies": len(rows),
        "validation_pass": len(rows),
        "assessed_arm_records": total_arms,
        "g4_regions": total_regions,
        "assessed_arms_with_zero_g4": total_zero_g4_arms,
        "boundary_statuses": dict(boundary_statuses),
        "assessed_arms_by_chromosome": dict(sorted(per_chrom.items())),
        "assessed_arms_by_type": dict(sorted(per_arm_type.items())),
        "mean_g4_per_assembly": (
            total_regions / len(rows)
        ),
        "min_g4_per_assembly": min(sample_totals),
        "max_g4_per_assembly": max(sample_totals),
        "extraction_window_bp": 100000,
        "g4hunter_window": 25,
        "g4hunter_threshold": 1.2,
        "coordinates": "0-based half-open",
    }

    (tmp / "cohort_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )

    if OUTPUT.exists():
        OUTPUT.rmdir()
    tmp.rename(OUTPUT)

    print("\n=== COHORT AGGREGATION COMPLETE ===")
    print(json.dumps(summary, indent=2))
    print(f"\nOutput: {OUTPUT}")

except Exception:
    print(f"Aggregation failed. Partial data retained at {tmp}")
    raise
