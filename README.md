# HPRC Release 2: haplotype-resolved subtelomeric G4 predictions and their variability

Reproducible, stage-separated **PBS / MetaCentrum** workflow for identifying candidate subtelomeric regions of human haplotype assemblies and predicting G-quadruplex-forming sequences with G4Hunter. This README describes the **V5 analysis actually completed**, not the earlier archived terminal-100-kb pilot pipelines. Steps 17–21 then compare the predicted G4 between haplotypes.

## Reported run

| Metric | Result |
| --- | ---: |
| Assemblies processed and computationally validated | **460 / 460** |
| Accepted chromosome-arm records across assemblies | **17,875** |
| Predicted G4 regions | **3,507,235** |
| Accepted p-arm / q-arm records | **8,115 / 9,760** |
| G4 predictions per assembly, mean | **7,624.42** |
| G4 predictions per assembly, range | **5,542–8,891** |
| Accepted arms with no G4 predictions | **0** |
| Boundary annotations | **17,875 provisional** |
| Subtelomeric extraction window | **100,000 bp** |
| G4Hunter window / threshold | **25 nt / 1.2** |
| Coordinate convention | **0-based, half-open** |

These are *predicted G4 candidate regions*, not experimentally demonstrated G-quadruplex structures. `PASS` validates internal consistency of reconstructed sequences, boundary coordinates, G4 coordinates and counts; it **does not** independently establish a biological telomere boundary or prove complete telomere assemblies. Retain `boundary_status=provisional` in analysis.

| Comparison between haplotypes (steps 17–21) | Result |
| --- | ---: |
| G4 loci conserved (≥ 95 %) / variable / rare (< 5 %) | **64 % / 25 % / 11 %** |
| Single-base variants switching the G4 prediction | **292** |
| Arm not analysed (too few haplotypes reach the telomere) | **13p** |

## Method overview

1. **Inventory** phased haplotype assemblies (stable `sample_id`, inventory index, FASTA path). Never reorder the manifest while arrays are running.
2. **Prepare the reference** CHM13v2.0 and indices; prepare the Compleasm `primates_odb12.2` dataset.
3. **QC:** `samtools faidx`, SeqKit statistics, Compleasm with `miniprot` and `hmmsearch`; QUAST may be optional in the original implementation. Compleasm quantifies ortholog completeness, not similarity to CHM13.
4. **Alignment:** minimap2 assembly-to-CHM13 mapping and reference-coverage assessment.
5. **V5 extraction:** conservative chromosome-backbone/orientation checks, chromosome-end mapping and canonical telomere-repeat evidence; extract oriented **100-kb post-boundary subtelomeric candidate sequences**. Non-qualifying ends are *missing/unassessed*, not zero-G4 arms.
6. **G4 detection:** run `g4hunterpy3.core.scan_sequence` (window 25 nt; threshold 1.2) and merge/report candidate regions. Output `g4_regions.tsv`, `g4_arms.tsv`, assembly-coordinate BED and parameters.
7. **Per-assembly validation:** reproduce FASTA/coordinates/sequence/count checks and write `validation_v5/validation_summary.json`; `PASS` only for internally consistent results.
8. **Cohort aggregation:** concatenate validated per-arm and per-region records, check per-arm counts, per-assembly counts and validation totals, and generate the four summary outputs.
9. **Comparison between haplotypes (steps 17–21):** align each subtelomere to CHM13, or to a medoid haplotype where CHM13 fits few haplotypes; lift every G4 into these coordinates; group overlapping G4 of different haplotypes into loci; classify each locus as conserved (≥ 95 % of covered haplotypes), variable or rare (< 5 %); compare alleles and plot the results.

**Important:** V5 uses *post-telomeric-boundary* candidate windows. Older archived pipelines that extracted the terminal 100 kb (including the telomere) are **not equivalent** and should not be substituted for V5.

## Source code and expected layout

All scripts of the reported run are in `scripts/`; data, references and results are not tracked in Git.

```text
PATH/TO/PV269_project/
├── .venv/                              # local; NOT tracked in Git
├── assemblies/                        # source FASTA; NOT tracked in Git
├── chm13v2.0.fa                        # reference FASTA; NOT tracked in Git
├── databases/compleasm/               # BUSCO datasets; NOT tracked in Git
├── metadata/
│   ├── hprc_assemblies.tsv             # original manifest (local paths)
│   └── hprc_v5_batch.tsv               # batch rows: inventory index, sample ID, FASTA path
├── scripts/
│   ├── 02_qc.pbs
│   ├── 03_align.pbs
│   ├── 04_extract_ends_v5.pbs
│   ├── 05_g4hunter_v5.pbs
│   ├── 07_validate_v5.py
│   ├── 09_hprc_v5_stage.pbs
│   ├── 14_aggregate_v5.py
│   ├── 16_aggregate_cohort_v5.pbs
│   ├── 17_overview.pbs
│   ├── 17_overview.py
│   ├── 17_plot_overview.py
│   ├── 18_align_to_chm13.pbs
│   ├── 18_check_coverage.py
│   ├── 18_cohort_reference.pbs
│   ├── 18_lift_g4.pbs
│   ├── 18_lift_g4.py
│   ├── 18_telomere_remnant.py
│   ├── 19_loci.pbs
│   ├── 19_loci.py
│   ├── 19b_alleles.pbs
│   ├── 19b_alleles.py
│   ├── 20_island_blocks.py
│   ├── 20_islands.py
│   ├── 20_plot_allele_examples.py
│   ├── 20_plot_chr16p.py
│   ├── 20_plot_chromomap.py
│   ├── 20_plot_classes.py
│   ├── 20_plot_extras.py
│   ├── 20_plot_locus_map.py
│   ├── 20_plot_two_versions.py
│   ├── 20_plots.pbs
│   ├── 20_plots_extra.pbs
│   ├── 20_variability_sources.py
│   ├── 21_chr16p_low.pbs
│   ├── plot_style.py
│   └── run_analysis.sh
├── logs/analysis/
└── results/
    ├── analysis/
    └── hprc_g4_steps/
        ├── samples/<sample_id>/qc,alignment,ends_v5,g4_v5,validation_v5/
        └── cohort_v5/
            ├── cohort_summary.json
            ├── sample_status.tsv
            ├── g4_by_arm.tsv
            └── g4_regions.tsv
```

## Prerequisites

- Linux compute environment with PBS Pro / compatible PBS array scheduling, `qsub`, `qstat`, local scratch (`$SCRATCHDIR`), enough storage for human haplotype assemblies, and access to CHM13v2.0 and HPRC R2 assembly FASTAs.
- Python 3.11 was used for the reported run. Install Python dependencies from `requirements.txt`; the versions used are pinned in `requirements.lock.txt`.
- Independently installed executables: `minimap2`, `samtools`, `seqkit`, `miniprot`, `hmmsearch` (HMMER), `compleasm` 0.2.10, and optionally `quast.py`; versions of individual binaries from the original run are not all established. `g4hunterpy3` must provide `g4hunterpy3.core.scan_sequence`.
- Respect the upstream licenses and distribution terms of human assemblies, CHM13, Compleasm datasets, executables, and Python packages. Raw assemblies and databases should be obtained from their primary distribution channels; **do not commit them to GitHub**.

## Reproduction on a fresh machine / HPC account

The exact invocation of `scripts/09_hprc_v5_stage.pbs` is deployment-specific: inspect its current `STAGE`, `SAMPLE_INDEX`, array-index and dependency conventions before running. The commands below are a **template**, not a claim that the HPC array command is identical across PBS installations.

```bash
# 1. Clone the source-export repository and configure its location.
git clone https://github.com/TomasJ002/PV269_project.git PATH/TO/PV269_project
cd PATH/TO/PV269_project
export PROJECT="$(pwd -P)"

# 2. Create and activate Python 3.11 environment.
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt

# 3. Install bioinformatics CLI tools, fetch CHM13v2.0 and HPRC R2
#    assemblies, and populate databases/compleasm/primates_odb12.2
#    using their official distribution and documentation.

# 4. Generate/inspect the manifest. Do NOT reuse absolute paths
#    from someone else's metadata/hprc_v5_batch.tsv.
#    Review the exported inventory implementation and command options.
#    The active V5 batch file uses three tab-separated columns:
#    original_inventory_index<TAB>sample_id<TAB>assembly_path

# 5. Confirm all scripts use $PROJECT and $SCRATCHDIR,
#    examine queue directives and resource limits, then submit arrays:
#    QC + alignment (independent) -> ends -> G4 -> validation.
#    Use afterany dependencies with per-sample prerequisite checks
#    and a separate recovery for any missing .done checkpoints.

# 6. Only after all validation summaries are PASS, aggregate:
qsub -v "PROJECT=$PROJECT" scripts/16_aggregate_cohort_v5.pbs

# 7. After the aggregation, compare G4 between haplotypes (steps 17-21).
#    Each job waits for the jobs whose outputs it reads; to rerun from
#    a later step set START (overview align cohort lift loci alleles
#    figures chr16p).
PROJECT="$PROJECT" bash scripts/run_analysis.sh
```

**Compleasm storage and concurrency precautions:** Run Compleasm *on local scratch*, with a **private writable cache per PBS task** for `file_versions.tsv`/`.hash` to prevent concurrent cache writes. Reuse large read-only lineage data where safe. Only copy `compleasm/summary.txt` into durable project storage, not the multi-gigabyte `hmmer_output` or other intermediates. Keep in mind a default ACL or a filesystem inode quota may be more restrictive than free disk bytes.

**Dependencies:** per-task QC and alignment can run in parallel. Extraction requires both `qc/.done` and `alignment/.done`; G4 requires `ends_v5/.done`; validation requires `g4_v5/.done`. The reported cohort used PBS `afterany` links so one failed assembly did not block the rest; verify each sample's prerequisites independently and rerun missing tasks before interpreting completeness.

**Reference and coordinates:** CHM13 chromosome/arm assignment does not imply base-level liftover; assembly coordinates are based on the input contig. BED and `*_0based` / `*_exclusive` columns are 0-based half-open. Chromosome-end biological boundaries are provisional.

**Steps 17–21:** the reported run aligned each window to the last 1 Mb of its CHM13 arm (`END_BP=1000000`; the default 200 kb misses windows of chr11p and chr18p). A window with more than 100 TTAGGG/CCCTAA motifs in its 3 kb next to the telomere still holds telomere and is not used as a cohort reference (`18_telomere_remnant.py`). Loci covered by fewer than 50 haplotypes are left out. `20_islands.py` must run before `20_island_blocks.py` and `20_variability_sources.py`; `run_analysis.sh` and `20_plots_extra.pbs` keep this order.

## Verification

```bash
# On an HPC node or login node for these small checks:
export PROJECT="$(pwd -P)"
python - <<'PY'
import csv, json, os
from pathlib import Path
p = Path(os.environ['PROJECT'])
manifest = list(csv.reader((p/'metadata/hprc_v5_batch.tsv').open(), delimiter='\t'))
assert len(manifest) == 460, len(manifest)
root = p/'results/hprc_g4_steps/samples'
for _, sample, _ in manifest:
    b = root/sample
    for s in ('qc','alignment','ends_v5','g4_v5'):
        assert (b/s/'.done').is_file(), (sample, s)
    report = json.loads((b/'validation_v5/validation_summary.json').read_text())
    assert report['status'] == 'PASS', sample
summary = json.loads((p/'results/hprc_g4_steps/cohort_v5/cohort_summary.json').read_text())
assert summary['total_assemblies'] == 460
assert summary['validation_pass'] == 460
assert summary['assessed_arm_records'] == 17875
assert summary['g4_regions'] == 3507235
print('Reported-run checkpoints and cohort counts verified.')
PY
```

The published values are a **reference result**, not a requirement for unrelated cohorts or different software versions. For replication, record the assembly release/checksums, reference checksum, full software versions, G4Hunter implementation revision, and all extraction/QC settings.

## Outputs, interpretation, and limitations

- `sample_status.tsv`: one row per assembly, validation status and counts (460 data rows for the reported run).
- `g4_by_arm.tsv`: `sample_id,ref_chrom,arm,length_bp,g4_count,g4_per_100kb,telomere_bp,boundary_status` (17,875 data rows).
- `g4_regions.tsv`: one prediction per row, with contig, assembly/subtelomere coordinates, strand, score, sequence and `boundary_status` (3,507,235 data rows). This file was ~691 MB uncompressed in the reported run.
- `cohort_summary.json`: cross-sample counts, p/q and chromosome summaries, parameters.

G4 regions are predictions, potentially merged from overlapping scoring windows; don't automatically interpret the region score as the raw individual-window threshold. Counts are conditional on *accepted* arms, so compare G4 densities on comparable denominator lengths and explicitly handle unassessed arms. Do not equate fewer accepted arms with lower G4 biology. The baseline uses 100-kb candidate windows; absence of experimental G4/telomere validation is a limitation.

Steps 17–21 write to `results/analysis/<step>/`; the main tables are `19_loci/loci.tsv` (one row per G4 locus with its class) and `19b_alleles/locus_variants.tsv` (alleles per locus). A locus counts as variable only when the G4 prediction itself differs between haplotypes; haplotypes without aligned sequence at a locus are left out. Clusters of variable and rare loci were checked against the CHM13 repeat annotation (UCSC Genome Browser, `hs1`): on 4q and 10q they lie in the D4Z4 macrosatellite (annotated by RepeatMasker as LSau and beta satellite), on Xp, 1p and 11p in tandem repeats.

## Provenance and citations

- **Input data:** Human Pangenome Reference Consortium (HPRC) Release 2 phased haplotype assemblies; cite the relevant HPRC release/publication.
- **Reference:** CHM13v2.0, T2T consortium; cite the reference assembly publication.
- **Compleasm / BUSCO:** cite the implementation and dataset/version used.
- **G4Hunter:** cite the original method and the Python port / repository actually used.
- **UCSC Genome Browser:** CHM13 (`hs1`) repeat tracks used to annotate clusters in steps 17–21.
- **Pipeline:** cite this repository, its commit and any DOI on release. Add exact accessions, assembly/CHM13 checksums and commit hashes in `metadata/run_provenance.json` before publication.

No local account IDs, internal HPC paths, FASTA files, NFS directories, PBS logs or raw ~691-MB output are intended for public version control by default. The project-source export must be reviewed before publishing.

## Portable PBS submission

PBS scripts do not contain user-specific storage paths.

Before submitting jobs, configure the project root and create the log directory:

    export PROJECT="PATH/TO/PV269_project"
    mkdir -p "$PROJECT/logs/analysis"

Submit a PBS job with an explicit output destination:

    qsub -v "PROJECT=$PROJECT" \
         -o "$PROJECT/logs/analysis/" \
         "$PROJECT/scripts/17_overview.pbs"

PBS directives are interpreted by qsub before the shell executes.
Therefore, do not use shell variables directly inside #PBS -o directives.

For reproducibility, configure the input assembly manifest, CHM13
reference, required software, and PBS dependencies before submission.
