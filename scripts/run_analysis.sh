#!/bin/bash
# Submits steps 17-21 to PBS, each job waiting for the jobs it reads from.
# Usage: PROJECT=/path/to/PV269_project bash scripts/run_analysis.sh
# Rerun from a later step: START=loci bash scripts/run_analysis.sh
# Steps: overview align cohort lift loci alleles figures chr16p

set -Eeuo pipefail

: "${PROJECT:?PROJECT environment variable required}"
cd "$PROJECT"

LOG="$PROJECT/logs/analysis/"
mkdir -p "$LOG"

STEPS=(overview align cohort lift loci alleles figures chr16p)
START="${START:-overview}"

if [[ ! " ${STEPS[*]} " =~ " ${START} " ]]; then
    echo "Unknown START '$START'; use one of: ${STEPS[*]}" >&2
    exit 1
fi

# Steps before START are taken as done; their outputs must already exist.
started=0
run() {
    [[ "$1" == "$START" ]] && started=1
    [[ $started == 1 ]]
}

# A dependency option for the jobs given, skipping steps that were not submitted.
after() {
    local ids=()
    for j in "$@"; do [[ -n "$j" ]] && ids+=("$j"); done
    (( ${#ids[@]} )) && printf -- "-W depend=afterok:%s" "$(IFS=:; echo "${ids[*]}")"
    return 0
}

submit() {
    # $1 job name for the printout, $2 extra -v variables or "", $3 dependency option, rest qsub options and script.
    local name="$1" vars="$2" dep="$3"; shift 3
    local id
    id=$(qsub -o "$LOG" -v "PROJECT=$PROJECT${vars:+,$vars}" $dep "$@")
    echo "$name: $id" >&2
    echo "$id"
}

J17= J18A= J18C= J18L= J19= J19B=

run overview && J17=$(submit overview "" "" scripts/17_overview.pbs)
run align    && J18A=$(submit align "END_BP=1000000" "" scripts/18_align_to_chm13.pbs)
run cohort   && J18C=$(submit cohort "" "$(after "$J18A")" scripts/18_cohort_reference.pbs)
run lift     && J18L=$(submit lift "" "$(after "$J17" "$J18A" "$J18C")" scripts/18_lift_g4.pbs)
run loci     && J19=$(submit loci "" "$(after "$J18L")" -l walltime=00:30:00 scripts/19_loci.pbs)
run alleles  && J19B=$(submit alleles "" "$(after "$J19")" -l walltime=01:00:00 scripts/19b_alleles.pbs)

if run figures; then
    D=$(after "$J17" "$J19B")
    submit plots "" "$D" scripts/20_plots.pbs >/dev/null
    submit plots_extra "" "$D" scripts/20_plots_extra.pbs >/dev/null
    submit plots_more "" "$D" scripts/20_plots_more.pbs >/dev/null
fi

run chr16p && submit chr16p_low "" "$(after "$J19B")" scripts/21_chr16p_low.pbs >/dev/null

echo "Submitted. Watch with: qstat -u \$USER" >&2
