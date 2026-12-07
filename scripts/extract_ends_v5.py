#!/usr/bin/env python3
import csv
import gzip
import json
import os
import re
import sys
from collections import defaultdict
from pathlib import Path

import pysam

assembly, paf, output, sample = sys.argv[1:]
output = Path(output)
output.mkdir(parents=True, exist_ok=True)

ARM_WINDOW = 100_000
ANCHOR_MIN = 1_000_000
IDENTITY_MIN = 0.75
REF_GAP_MAX = 20_000_000
BIN = 100
SCAN = 50_000
CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
CHROM_SET = set(CHROMS)

RC = str.maketrans("ACGTN", "TGCAN")

def reverse_complement(s):
    return s.translate(RC)[::-1]

def union_length(intervals):
    if not intervals:
        return 0
    intervals = sorted(intervals)
    start, end = intervals[0]
    total = 0
    for a, b in intervals[1:]:
        if a <= end:
            end = max(end, b)
        else:
            total += end - start
            start, end = a, b
    return total + end - start

# Long, chromosome-specific alignment anchors.
hits = defaultdict(list)

with gzip.open(paf, "rt") as f:
    for line in f:
        v = line.rstrip("\n").split("\t")
        if len(v) < 12 or v[5] not in CHROM_SET:
            continue

        block = int(v[10])
        matches = int(v[9])
        mapq = int(v[11])

        if (
            block < ANCHOR_MIN
            or mapq < 20
            or matches / max(1, block) < IDENTITY_MIN
        ):
            continue

        hits[v[0]].append({
            "chrom": v[5],
            "strand": v[4],
            "qs": int(v[2]),
            "qe": int(v[3]),
            "rs": int(v[7]),
            "re": int(v[8]),
            "rlen": int(v[6]),
            "mapq": mapq,
        })

# Evaluate chromosome ownership and orientation.
owners = {}
backbone_rows = []

for contig, blocks in hits.items():
    chrom_intervals = defaultdict(list)
    for b in blocks:
        chrom_intervals[b["chrom"]].append(
            (b["qs"], b["qe"])
        )

    scores = {
        chrom: union_length(intervals)
        for chrom, intervals in chrom_intervals.items()
    }
    ranked = sorted(
        scores.items(), key=lambda x: x[1], reverse=True
    )

    chrom, main_bp = ranked[0]
    second_bp = ranked[1][1] if len(ranked) > 1 else 0

    primary = [
        b for b in blocks if b["chrom"] == chrom
    ]

    plus_bp = union_length([
        (b["qs"], b["qe"])
        for b in primary if b["strand"] == "+"
    ])
    minus_bp = union_length([
        (b["qs"], b["qe"])
        for b in primary if b["strand"] == "-"
    ])

    strand = "+" if plus_bp >= minus_bp else "-"
    orientation_fraction = (
        max(plus_bp, minus_bp) /
        max(1, plus_bp + minus_bp)
    )

    # Check collinearity on non-overlapping long anchors.
    oriented = sorted(
        [b for b in primary if b["strand"] == strand],
        key=lambda b: b["rs"]
    )

    pairs = 0
    concordant = 0
    previous = None

    for b in oriented:
        if previous is not None and (
            b["rs"] >= previous["re"]
        ):
            pairs += 1
            q_delta = b["qs"] - previous["qs"]
            if (q_delta > 0) == (strand == "+"):
                concordant += 1
        if previous is None or b["re"] > previous["re"]:
            previous = b

    collinearity = (
        concordant / pairs if pairs else None
    )

    status = "accepted"
    if main_bp < 5_000_000:
        status = "insufficient_backbone"
    elif second_bp and main_bp < 3 * second_bp:
        status = "ambiguous_chromosome"
    elif orientation_fraction < 0.90:
        status = "mixed_orientation"
    elif collinearity is not None and collinearity < 0.80:
        status = "discordant_synteny"

    backbone_rows.append({
        "contig": contig,
        "chrom": chrom,
        "strand": strand,
        "main_bp": main_bp,
        "second_bp": second_bp,
        "orientation_fraction": round(
            orientation_fraction, 5
        ),
        "collinearity_fraction": (
            "" if collinearity is None
            else round(collinearity, 5)
        ),
        "status": status,
    })

    if status == "accepted":
        owners[contig] = (chrom, strand)

def detect_telomere(edge, arm):
    # edge is in reference-forward orientation.
    seq = edge[:SCAN] if arm == "p" else edge[-SCAN:][::-1]
    motif = "CCCTAA" if arm == "p" else "GGGATT"

    mask = bytearray(len(seq))
    start = 0

    while True:
        p = seq.find(motif, start)
        if p < 0:
            break
        mask[p:p+6] = b"\x01" * 6
        start = p + 1

    density = [
        sum(mask[i:i+BIN]) / BIN
        for i in range(0, len(seq)-BIN+1, BIN)
    ]

    seed = None
    for i in range(min(20, len(density))):
        if density[i] < 0.25:
            continue
        if sum(x >= 0.15 for x in density[i:i+5]) >= 3:
            seed = i
            break

    if seed is None:
        return None, None, 0, "no_terminal_repeat_seed"

    last = seed
    low_run = 0

    for i in range(seed, len(density)):
        if density[i] >= 0.15:
            last = i
            low_run = 0
        else:
            low_run += 1
        if low_run >= 2:
            break

    boundary = (last + 1) * BIN
    offset = seed * BIN
    covered = sum(mask[offset:boundary])

    if covered < 300:
        return None, offset, covered, "short_repeat_tract"
    if boundary >= SCAN - 2*BIN:
        return None, offset, covered, "tract_exceeds_scan"

    return boundary, offset, covered, "accepted_provisional"

candidate_rows = []
accepted = []

with pysam.FastaFile(assembly) as fa:
    for chrom in CHROMS:
        for arm in ("p", "q"):
            candidates = []

            for contig, (owner, strand) in owners.items():
                if owner != chrom:
                    continue

                blocks = [
                    b for b in hits[contig]
                    if b["chrom"] == chrom
                    and b["strand"] == strand
                ]
                if not blocks:
                    continue

                gap = min(
                    b["rs"] if arm == "p"
                    else b["rlen"] - b["re"]
                    for b in blocks
                )

                if gap > REF_GAP_MAX:
                    continue

                qlen = fa.get_reference_length(contig)
                side = (
                    "left"
                    if (arm == "p") == (strand == "+")
                    else "right"
                )

                if side == "left":
                    edge = fa.fetch(
                        contig, 0, min(qlen, SCAN)
                    ).upper()
                else:
                    edge = fa.fetch(
                        contig, max(0, qlen-SCAN), qlen
                    ).upper()

                if strand == "-":
                    edge = reverse_complement(edge)

                boundary, offset, coverage, status = (
                    detect_telomere(edge, arm)
                )

                row = {
                    "ref_chrom": chrom,
                    "arm": arm,
                    "contig": contig,
                    "strand": strand,
                    "physical_side": side,
                    "ref_gap_bp": gap,
                    "telomere_bp": (
                        boundary if boundary is not None else ""
                    ),
                    "terminal_offset_bp": (
                        offset if offset is not None else ""
                    ),
                    "repeat_covered_bp": coverage,
                    "status": status,
                }
                candidates.append(row)

            valid = [
                r for r in candidates
                if r["status"] == "accepted_provisional"
            ]

            if len(valid) > 1:
                for r in valid:
                    r["status"] = "ambiguous_multiple_contigs"
            elif len(valid) == 1:
                accepted.append(valid[0])

            if candidates:
                candidate_rows.extend(candidates)
            else:
                candidate_rows.append({
                    "ref_chrom": chrom,
                    "arm": arm,
                    "contig": "",
                    "strand": "",
                    "physical_side": "",
                    "ref_gap_bp": "",
                    "telomere_bp": "",
                    "terminal_offset_bp": "",
                    "repeat_covered_bp": 0,
                    "status": "no_suitable_backbone",
                })

    # Do not reuse physical termini for different arms.
    used = defaultdict(list)
    for r in accepted:
        used[(r["contig"], r["physical_side"])].append(r)

    for rows in used.values():
        if len(rows) > 1:
            for r in rows:
                r["status"] = "ambiguous_cross_arm"

    accepted = [
        r for r in accepted
        if r["status"] == "accepted_provisional"
    ]

    columns = [
        "fasta_id", "sample_id", "ref_chrom", "arm",
        "query_contig", "query_start_0based",
        "query_end_exclusive", "query_strand_to_ref",
        "length_bp", "telomere_bp",
        "terminal_offset_bp", "boundary_status"
    ]

    extracted = []

    with (output/"subtelomeric_100kb.fa").open("w") as ff:
        for r in accepted:
            contig = r["contig"]
            length = fa.get_reference_length(contig)
            boundary = int(r["telomere_bp"])

            if r["physical_side"] == "left":
                a, b = boundary, boundary + ARM_WINDOW
            else:
                b = length - boundary
                a = b - ARM_WINDOW

            if a < 0 or b > length:
                r["status"] = "insufficient_length"
                continue

            seq = fa.fetch(contig, a, b).upper()
            if seq.count("N") > ARM_WINDOW * 0.01:
                r["status"] = "excessive_N_content"
                continue

            if r["strand"] == "-":
                seq = reverse_complement(seq)

            ident = f"{sample}__{r['ref_chrom']}_{r['arm']}"
            ff.write(f">{ident}\n")
            for i in range(0, len(seq), 80):
                ff.write(seq[i:i+80] + "\n")

            extracted.append({
                "fasta_id": ident,
                "sample_id": sample,
                "ref_chrom": r["ref_chrom"],
                "arm": r["arm"],
                "query_contig": contig,
                "query_start_0based": a,
                "query_end_exclusive": b,
                "query_strand_to_ref": r["strand"],
                "length_bp": len(seq),
                "telomere_bp": boundary,
                "terminal_offset_bp": r["terminal_offset_bp"],
                "boundary_status": "provisional",
            })

def write_tsv(name, rows, fields):
    with (output/name).open("w", newline="") as f:
        w = csv.DictWriter(
            f, fieldnames=fields,
            delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)

write_tsv(
    "backbone_v5.tsv", backbone_rows,
    ["contig", "chrom", "strand", "main_bp",
     "second_bp", "orientation_fraction",
     "collinearity_fraction", "status"]
)
write_tsv(
    "candidate_ends_v5.tsv", candidate_rows,
    ["ref_chrom", "arm", "contig", "strand",
     "physical_side", "ref_gap_bp", "telomere_bp",
     "terminal_offset_bp", "repeat_covered_bp",
     "status"]
)
write_tsv("extraction_coordinates.tsv", extracted, columns)

summary = {
    "sample": sample,
    "extracted_arms": len(extracted),
    "subtelomeric_window_bp": ARM_WINDOW,
    "boundary_method": "canonical_repeat_density_v5",
    "boundary_validation": "provisional",
    "backbone_validation": "chromosome_orientation_collinearity"
}

(output/"extraction_summary.json").write_text(
    json.dumps(summary, indent=2) + "\n"
)

print(json.dumps(summary, indent=2))
