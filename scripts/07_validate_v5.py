import os
#!/usr/bin/env python3

import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import pysam

SAMPLE = os.environ["SAMPLE"]
ASSEMBLY = Path(os.environ["ASSEMBLY"])
BASE = Path(
    "results/hprc_g4_steps/samples"
) / SAMPLE

ENDS = BASE / "ends_v5"
G4 = BASE / "g4_v5"
REPORT = BASE / "validation_v5"
REPORT.mkdir(exist_ok=True)

WINDOW = 100000
BIN = 100
MAX_SCAN = 50000

errors = []
warnings = []
checks = Counter()


def fail(message):
    errors.append(message)


def warn(message):
    warnings.append(message)


def read_tsv(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def read_fasta(path):
    records = {}
    name = None
    sequence = []

    with path.open() as f:
        for line in f:
            line = line.strip()

            if line.startswith(">"):
                if name is not None:
                    if name in records:
                        fail(f"Duplicate FASTA ID: {name}")
                    records[name] = "".join(sequence).upper()

                name = line[1:].split()[0]
                sequence = []
            else:
                sequence.append(line)

    if name is not None:
        if name in records:
            fail(f"Duplicate FASTA ID: {name}")
        records[name] = "".join(sequence).upper()

    return records


RC = str.maketrans("ACGTN", "TGCAN")


def reverse_complement(seq):
    return seq.translate(RC)[::-1]


def reproduce_boundary(seq, arm):
    """Independently reproduce the V4 repeat-density rule."""

    terminal = (
        seq[:MAX_SCAN]
        if arm == "p"
        else seq[-MAX_SCAN:][::-1]
    )

    motif = "CCCTAA" if arm == "p" else "GGGATT"
    mask = bytearray(len(terminal))

    pos = 0
    while True:
        j = terminal.find(motif, pos)
        if j < 0:
            break
        mask[j:j+6] = b"\x01" * 6
        pos = j + 1

    densities = [
        sum(mask[i:i+BIN]) / BIN
        for i in range(0, len(terminal)-BIN+1, BIN)
    ]

    seed = None
    for i in range(min(2000 // BIN, len(densities))):
        if densities[i] < 0.25:
            continue
        if sum(d >= 0.15 for d in densities[i:i+5]) >= 3:
            seed = i
            break

    if seed is None:
        return None, None, 0

    last = seed
    low_run = 0

    for i in range(seed, len(densities)):
        if densities[i] >= 0.15:
            last = i
            low_run = 0
        else:
            low_run += 1

        if low_run >= 2:
            break

    boundary = (last + 1) * BIN
    coverage = sum(mask[seed*BIN:boundary])

    if coverage < 300:
        return None, seed*BIN, coverage

    if boundary >= MAX_SCAN - 2*BIN:
        return None, seed*BIN, coverage

    return boundary, seed*BIN, coverage


coords = read_tsv(
    ENDS / "extraction_coordinates.tsv"
)
regions = read_tsv(G4 / "g4_regions.tsv")
arm_summary = read_tsv(G4 / "g4_arms.tsv")
fasta = read_fasta(ENDS / "subtelomeric_100kb.fa")

print("=== INPUTS ===")
print("Extracted arms:", len(coords))
print("FASTA records:", len(fasta))
print("G4 regions:", len(regions))
print("G4 arm summaries:", len(arm_summary))

if not ASSEMBLY.with_suffix(ASSEMBLY.suffix + ".fai").exists():
    pysam.faidx(str(ASSEMBLY))

ids = Counter(r["fasta_id"] for r in coords)
arms = Counter((r["ref_chrom"], r["arm"]) for r in coords)
physical_ends = Counter(
    (
        r["query_contig"],
        "left" if (
            (r["arm"] == "p") ==
            (r["query_strand_to_ref"] == "+")
        ) else "right"
    )
    for r in coords
)

for key, count in ids.items():
    if count != 1:
        fail(f"Duplicate fasta_id: {key}")

for key, count in arms.items():
    if count != 1:
        fail(f"Duplicate chromosome arm: {key}")

for key, count in physical_ends.items():
    if count != 1:
        fail(f"Physical contig end reused: {key}")

metadata = {r["fasta_id"]: r for r in coords}
g4_counts = Counter()
boundary_rows = []

with pysam.FastaFile(str(ASSEMBLY)) as reference:

    for ident, m in metadata.items():
        if ident not in fasta:
            fail(f"Missing FASTA record: {ident}")
            continue

        seq = fasta[ident]
        contig = m["query_contig"]
        start = int(m["query_start_0based"])
        end = int(m["query_end_exclusive"])
        strand = m["query_strand_to_ref"]
        arm = m["arm"]
        tel = int(m["telomere_bp"])

        qlen = reference.get_reference_length(contig)

        if not (0 <= start < end <= qlen):
            fail(f"Invalid assembly coordinates: {ident}")
            continue

        if end-start != WINDOW or len(seq) != WINDOW:
            fail(f"Wrong interval length: {ident}")
            continue

        original = reference.fetch(
            contig, start, end
        ).upper()

        expected = (
            original if strand == "+"
            else reverse_complement(original)
        )

        if seq != expected:
            fail(f"FASTA/assembly mismatch: {ident}")
        else:
            checks["fasta_matches"] += 1

        physical_side = (
            "left" if (
                (arm == "p") == (strand == "+")
            ) else "right"
        )

        if physical_side == "left":
            expected_start = tel
            expected_end = tel + WINDOW
            edge = reference.fetch(
                contig, 0, min(MAX_SCAN, qlen)
            ).upper()
        else:
            expected_end = qlen - tel
            expected_start = expected_end - WINDOW
            edge = reference.fetch(
                contig,
                max(0, qlen-MAX_SCAN),
                qlen
            ).upper()

        if (start, end) != (expected_start, expected_end):
            fail(f"Boundary/coordinate mismatch: {ident}")
        else:
            checks["boundary_coordinates"] += 1

        if strand == "-":
            edge = reverse_complement(edge)

        found, offset, coverage = reproduce_boundary(
            edge, arm
        )

        boundary_rows.append({
            "fasta_id": ident,
            "chromosome": m["ref_chrom"],
            "arm": arm,
            "reported_boundary": tel,
            "recomputed_boundary": found,
            "recomputed_offset": offset,
            "repeat_covered_bp": coverage,
            "consistent": found == tel
        })

        if found != tel:
            fail(
                f"Telomeric boundary mismatch: {ident}: "
                f"reported={tel}, recomputed={found}"
            )
        else:
            checks["telomeric_boundaries"] += 1

        recorded_offset = m.get(
            "terminal_offset_bp", ""
        )

        if recorded_offset not in ("", None):
            if int(recorded_offset) != offset:
                fail(f"Terminal offset mismatch: {ident}")

    for ident in fasta:
        if ident not in metadata:
            fail(f"FASTA record without metadata: {ident}")

    sequence_modes = Counter()

    for index, r in enumerate(regions, 1):
        ident = r["fasta_id"]

        if ident not in metadata or ident not in fasta:
            fail(f"G4 {index}: unknown FASTA ID")
            continue

        m = metadata[ident]
        seq = fasta[ident]

        s = int(r["subtel_start_0based"])
        e = int(r["subtel_end_exclusive"])
        a = int(r["assembly_start_0based"])
        b = int(r["assembly_end_exclusive"])

        if not (0 <= s < e <= len(seq)):
            fail(f"G4 {index}: invalid local coordinates")
            continue

        if b-a != e-s:
            fail(f"G4 {index}: inconsistent lengths")
            continue

        forward = m["query_strand_to_ref"] == "+"

        if forward:
            expected_a = int(m["query_start_0based"]) + s
            expected_b = int(m["query_start_0based"]) + e
        else:
            expected_a = int(m["query_end_exclusive"]) - e
            expected_b = int(m["query_end_exclusive"]) - s

        if (a, b) != (expected_a, expected_b):
            fail(f"G4 {index}: coordinate transformation mismatch")
        else:
            checks["g4_coordinates"] += 1

        fragment = seq[s:e]
        reported = r["sequence"].upper()

        if reported == fragment:
            sequence_modes["same_orientation"] += 1
        elif reported == reverse_complement(fragment):
            sequence_modes["reverse_complement"] += 1
        else:
            sequence_modes["mismatch"] += 1

        g4_counts[ident] += 1

    for r in arm_summary:
        ident = (
            r["sample_id"] + "__" +
            r["ref_chrom"] + "_" + r["arm"]
        )

        if ident not in metadata:
            fail(f"Unexpected G4 arm summary: {ident}")
            continue

        observed = g4_counts[ident]
        reported = int(r["g4_count"])

        if observed != reported:
            fail(
                f"G4 count mismatch {ident}: "
                f"{observed} != {reported}"
            )
        else:
            checks["g4_arm_counts"] += 1

    if len(arm_summary) != len(metadata):
        fail("Number of arm summaries does not match metadata")

    if len(regions) != sum(g4_counts.values()):
        fail("G4 count totals inconsistent")

if sequence_modes["mismatch"]:
    warn(
        f"{sequence_modes['mismatch']} G4 sequence fields "
        "do not match extracted intervals in either orientation"
    )

with (REPORT / "boundaries.tsv").open(
    "w", newline=""
) as f:
    fields = [
        "fasta_id", "chromosome", "arm",
        "reported_boundary", "recomputed_boundary",
        "recomputed_offset", "repeat_covered_bp",
        "consistent"
    ]
    writer = csv.DictWriter(
        f, fieldnames=fields,
        delimiter="\t", lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(boundary_rows)

summary = {
    "sample": SAMPLE,
    "extracted_arms": len(coords),
    "g4_regions": len(regions),
    "checks_passed": dict(checks),
    "g4_sequence_comparison": dict(sequence_modes),
    "errors": errors,
    "warnings": warnings,
    "status": "FAIL" if errors else (
        "PASS_WITH_WARNINGS" if warnings else "PASS"
    )
}

(REPORT / "validation_summary.json").write_text(
    json.dumps(summary, indent=2) + "\n"
)

print("\n=== VALIDATION ===")
for name, count in checks.items():
    print(f"{name}: {count}")

print("\nG4 sequence comparison:")
for name, count in sequence_modes.items():
    print(f"  {name}: {count}")

print("\nErrors:", len(errors))
for item in errors[:20]:
    print("ERROR:", item)

print("\nWarnings:", len(warnings))
for item in warnings[:20]:
    print("WARNING:", item)

print("\nSTATUS:", summary["status"])
print("Report:", REPORT)

sys.exit(1 if errors else 0)
