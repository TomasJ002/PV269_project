#!/usr/bin/env python3

# Flags windows that still hold telomeric repeat at their telomere side;
# 18_cohort_reference.pbs does not take such a window as an arm's medoid,
# since its sequence is shifted against the others.

import csv
import os
from pathlib import Path

PROJECT = Path(os.environ["PROJECT"]).resolve()
SAMPLES = PROJECT / "results/hprc_g4_steps/samples"
MANIFEST = PROJECT / "metadata/hprc_v5_batch.tsv"
COHORT = PROJECT / "results/hprc_g4_steps/cohort_v5/g4_by_arm.tsv"
OUTPUT = Path(os.environ.get(
    "OUTPUT", PROJECT / "results/analysis/18_align/telomere_remnant.tsv"))

# Telomere-side edge of the window that is searched, and the number of
# TTAGGG and CCCTAA motifs in it above which the window is flagged.
EDGE_BP = 3000
MAX_MOTIFS = 100

OUTPUT.parent.mkdir(parents=True, exist_ok=True)

telomere_bp = {}
with open(COHORT) as f:
    for row in csv.DictReader(f, delimiter="\t"):
        telomere_bp[(row["sample_id"], row["ref_chrom"] + row["arm"])] = row["telomere_bp"]


def read_fasta(path):
    name, parts = None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    yield name, "".join(parts)
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line)
    if name:
        yield name, "".join(parts)


with open(MANIFEST) as f:
    samples = [line.rstrip("\n").split("\t")[1] for line in f if line.strip()]

n = flagged = 0
with open(OUTPUT, "w") as out:
    out.write("sample_id\tarm_id\tedge_motifs\ttelomere_bp\tremnant\n")
    for sample in samples:
        fa = SAMPLES / sample / "ends_v5/subtelomeric_100kb.fa"
        for name, seq in read_fasta(fa):
            arm = name.split("__")[-1].replace("_", "")
            seq = seq.upper()
            # Windows are in CHM13 orientation: p starts at the telomere,
            # q ends at it.
            edge = seq[:EDGE_BP] if arm.endswith("p") else seq[-EDGE_BP:]
            motifs = edge.count("TTAGGG") + edge.count("CCCTAA")
            remnant = motifs > MAX_MOTIFS
            out.write(f"{sample}\t{arm}\t{motifs}\t{telomere_bp[(sample, arm)]}\t{remnant}\n")
            n += 1
            flagged += remnant

print(f"Windows: {n}, with telomeric remnant: {flagged}")
print(f"Saved: {OUTPUT}")
