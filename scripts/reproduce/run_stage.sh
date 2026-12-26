#!/usr/bin/env bash
# Chain of one stage (level C of REPRODUCING.md): arrangements, sweep, collect, analysis, comparison with data/.
#
#   scripts/reproduce/run_stage.sh [options] STAGE [STEP ...]
#   scripts/reproduce/run_stage.sh list
#
# STAGE: one of the stages listed by `list` (in dependency order), or `all` for all of them in that order.
# STEP (default: all): arrays   generate the arrangements and verify them against data/manifests/arrays_sha256.tsv
#                      sweep    run the sweeps of the stage (MODE=local: launch.py local; MODE=cluster: launch.py submit)
#                      collect  launch.py collect of every sweep of the stage
#                      analyse  the analyses of the stage; the tables go to $HG_REPRO/data (a copy of data/), never to data/
#                      compare  compare_data.py: the regenerated tables against data/
#                      calib    optional steps with a long cost that regenerate calibration constants (t3, t5, t6, t8)
#                      status | cost   launch.py status | cost of every sweep of the stage
#                      unpack ARCHIVE...   unpack SWEEP-results-DATE.tar.xz (launch.py pack) into HG_RUNS/SWEEP_results and link HG_RUNS/SWEEP
#                      all      arrays sweep collect analyse compare (with MODE=cluster it stops after submitting)
# Options: -n           print the commands, run nothing
#          -c           MODE=cluster (submit to SLURM; collect, analyse and compare are run later, when the jobs are done)
#          -s           with -c: launch.py submit --dry-run (writes the batches, does not call sbatch)
#          -j N         processes for the steps that parallelise (default: all cores)
# Environment: see scripts/reproduce/common.sh (HG_RUNS, HG_BIN, HG_BIN_STATIC, HYPER2D, P2D, HG_REPRO, JOBS).
set -euo pipefail

here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
STAGES=(fluid_control pilot lx_series topology t1 t2 ac s1 x1 b1 b1c t3 t4 t5 t6 t7 t8 local hp2 hp3 dense_flow r1 ex crossing_field videos ks g1_bruno2003 keppler calibration)

usage() { sed -n 2,22p "${BASH_SOURCE[0]}"; }

SUBMIT_DRY=0
while getopts ":ncsj:h" o; do
    case $o in
        n) export DRY=1 ;;
        c) export MODE=cluster ;;
        s) SUBMIT_DRY=1 ;;
        j) export JOBS=$OPTARG ;;
        h) usage; exit 0 ;;
        *) usage >&2; exit 2 ;;
    esac
done
shift $((OPTIND - 1))
[[ $# -ge 1 ]] || { usage >&2; exit 2; }
stage=$1
shift
steps=("$@")

if [[ $stage == list ]]; then
    for s in "${STAGES[@]}"; do
        # shellcheck disable=SC1090
        ( STAGE_DESC=''; source "$here/stages/$s.sh"; printf '%-14s %s\n' "$s" "$STAGE_DESC" )
    done
    exit 0
fi

# shellcheck disable=SC1091
source "$here/common.sh"

if [[ $stage == all ]]; then
    export SUBMIT_DRY
    for s in "${STAGES[@]}"; do
        "${BASH_SOURCE[0]}" "$s" "${steps[@]}" || exit 1
    done
    exit 0
fi

[[ -f $here/stages/$stage.sh ]] || die "unknown stage '$stage' (run_stage.sh list)"
STAGE_DESC=''
STAGE_SWEEPS=()
STAGE_ARRAYS=0
STAGE_NEEDS=''
# shellcheck disable=SC1090
source "$here/stages/$stage.sh"
[[ ${#steps[@]} -gt 0 ]] || steps=(all)
work_data_init

step_arrays() {
    say "$stage: arrangements"
    if declare -F stage_arrays >/dev/null; then
        mkdir -p "$ARR"
        stage_arrays
    else
        echo "(no arrangements of its own)"
    fi
    if [[ $STAGE_ARRAYS == 1 ]]; then
        local status=0
        run "$PY" "$SCRIPTS/tables/array_manifest.py" verify "$ARR/$stage" --stage "$stage" || status=$?
        [[ $status == 0 || $status == 3 ]] || die "$stage: the arrangements are not those of the stage"
        if [[ $status == 3 ]]; then
            [[ -z ${BIT_IDENTICAL:-} ]] || die "$stage: arrangements differ from the manifest (BIT_IDENTICAL is set)"
            mkdir -p "$HG_REPRO"
            touch "$HG_REPRO/other_arrays"
            echo "note: some arrangements are not bit-identical to those of the paper (other processor, compiler or C library). They are other"
            echo "      realisations of the same ensembles: the tables will be compared statistically."
        fi
    fi
    if [[ $DRY != 1 ]] && ! git -C "$ROOT" diff --quiet -- scripts/sweeps 2>/dev/null; then
        echo "note: the generator rewrote scripts/sweeps; the regenerated sweep differs from the tracked one:"
        git -C "$ROOT" diff --stat -- scripts/sweeps
    fi
}

step_sweep() {
    local sw
    for sw in "${STAGE_SWEEPS[@]}"; do
        say "$stage: sweep $sw ($MODE)"
        if [[ $MODE == cluster ]]; then
            if [[ $SUBMIT_DRY == 1 ]]; then
                run "$PY" "$SCRIPTS/launch.py" "$(sweep_file "$sw")" submit --dry-run
            else
                run "$PY" "$SCRIPTS/launch.py" "$(sweep_file "$sw")" submit
            fi
        else
            run "$PY" "$SCRIPTS/launch.py" "$(sweep_file "$sw")" local -j "$JOBS"
        fi
    done
}

step_collect() {
    local sw
    for sw in "${STAGE_SWEEPS[@]}"; do
        say "$stage: collect $sw"
        run "$PY" "$SCRIPTS/launch.py" "$(sweep_file "$sw")" status
        run "$PY" "$SCRIPTS/launch.py" "$(sweep_file "$sw")" collect
        link_results "$sw"
    done
}

step_analyse() {
    say "$stage: analysis (tables in $HG_DATA/$stage)"
    work_data_init
    purge_outputs "$stage"
    mkdir -p "$WORK"
    if declare -F stage_analyse >/dev/null; then stage_analyse; else echo "(nothing to analyse)"; fi
}

step_compare() {
    say "$stage: comparison with data/$stage"
    if ! grep -q "^$stage"$'\t' "$here/compare_spec.tsv"; then
        echo "(the stage has no table in data/: nothing to compare; its arrangements were verified against the manifest)"
        return 0
    fi
    if [[ $DRY == 1 ]]; then
        printf '+ compare_data.py --stage %s --new %s\n' "$stage" "$HG_DATA"
        return 0
    fi
    local skip=()
    if declare -F stage_skip >/dev/null; then mapfile -t skip < <(stage_skip); fi
    "$PY" "$here/compare_data.py" --stage "$stage" --new "$HG_DATA" --ref "$REF_DATA" ${BIT_IDENTICAL:+--bit-identical} \
        $([[ -f $HG_REPRO/other_arrays ]] && echo --other-arrays) \
        ${skip[@]:+--skip "${skip[@]}"}
}

step_calib() {
    if declare -F stage_calib >/dev/null; then say "$stage: calibration"; stage_calib; else echo "$stage has no calibration step"; fi
}

step_each_sweep() {  # step_each_sweep launch-subcommand
    local sw
    for sw in "${STAGE_SWEEPS[@]}"; do run "$PY" "$SCRIPTS/launch.py" "$(sweep_file "$sw")" "$1"; done
}

step_unpack() {
    [[ $# -ge 1 ]] || die "unpack needs the archive(s): run_stage.sh $stage unpack ARCHIVE..."
    local a top dir
    for a in "$@"; do
        top=$(basename "$a")
        [[ $top == *-results-* ]] || die "$a: not named SWEEP-results-DATE.tar.xz (launch.py pack)"
        top=${top%%-results-*}                         # the sweep directory the archive holds
        dir=$top
        [[ $top == b1_* ]] && dir=b1
        run mkdir -p "$HG_RUNS/${dir}_results"
        run tar -xJf "$a" -C "$HG_RUNS/${dir}_results"
        # the layout the analyses read is HG_RUNS/<sweep>/{runs,collect}
        run ln -sfn "${dir}_results/$top" "$HG_RUNS/$top"
        printf 'note: %s unpacked into %s/%s_results/%s and linked as %s/%s; if it has no collect/: launch.py SWEEP.toml collect\n' \
            "$top" "$HG_RUNS" "$dir" "$top" "$HG_RUNS" "$top"
    done
}

i=0
while [[ $i -lt ${#steps[@]} ]]; do
    s=${steps[$i]}
    case $s in
        arrays)  step_arrays ;;
        sweep)   step_sweep ;;
        collect) step_collect ;;
        analyse) step_analyse ;;
        compare) step_compare ;;
        calib)   step_calib ;;
        status)  step_each_sweep status ;;
        cost)    step_each_sweep cost ;;
        unpack)  step_unpack "${steps[@]:$((i + 1))}"; break ;;
        all)
            step_arrays
            step_sweep
            if [[ $MODE == cluster && ${#STAGE_SWEEPS[@]} -gt 0 ]]; then
                echo "Submitted. When the jobs are done: run_stage.sh $stage collect analyse compare"
            else
                step_collect
                step_analyse
                step_compare
            fi ;;
        *) die "unknown step '$s'" ;;
    esac
    i=$((i + 1))
done
