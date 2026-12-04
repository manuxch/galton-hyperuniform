# Shared definitions of the reproduction chain (sourced by run_stage.sh and by the stage recipes).
#
# Locations (environment variables; the defaults are those of scripts/hgpaths.py):
#   HG_RUNS      arrangements (HG_RUNS/arrays/<stage>), sweeps (HG_RUNS/<sweep>) and the work area (default <repo>/runs)
#   HG_BIN       executables of the build (<repo>/bin)
#   HG_BIN_STATIC  executables the sweeps run (sweep files use ${HG_BIN_STATIC}); on a workstation without bin-static/ the
#                chain uses HG_BIN, on a cluster build the static ones (README, "Build and test")
#   HYPER2D, P2D  the external generators built by scripts/setup_external.sh
#   HG_REPRO     work area of the chain (default HG_RUNS/reproduce): HG_REPRO/data is a copy of data/ where the
#                analyses write their tables; data/ itself is never written
#   JOBS         processes for the steps that parallelise (default: all cores)
#   DRY=1        print the commands, run nothing (run_stage.sh -n)
#   MODE=local|cluster   run the sweeps here (launch.py local) or submit them to SLURM (launch.py submit)

REPRO_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ROOT=$(cd "$REPRO_DIR/../.." && pwd)
SCRIPTS=$ROOT/scripts

HG_RUNS=${HG_RUNS:-$ROOT/runs}
HG_BIN=${HG_BIN:-$ROOT/bin}
HG_BIN_STATIC=${HG_BIN_STATIC:-$ROOT/bin-static}
if [[ ! -x $HG_BIN_STATIC/hyperGalton2D && -x $HG_BIN/hyperGalton2D ]]; then HG_BIN_STATIC=$HG_BIN; fi
HYPER2D=${HYPER2D:-$ROOT/external/build/hyperuniform2D/hyper2D}
P2D=${P2D:-$ROOT/external/build/persistence2D/persistence2D}
HG_REPRO=${HG_REPRO:-$HG_RUNS/reproduce}
REF_DATA=$ROOT/data
JOBS=${JOBS:-$(nproc)}
DRY=${DRY:-0}
MODE=${MODE:-local}
export HG_RUNS HG_BIN HG_BIN_STATIC HYPER2D P2D JOBS
# The analyses read and write their tables here; a table that a stage does not regenerate is the expected one.
export HG_DATA=$HG_REPRO/data
ARR=$HG_RUNS/arrays
WORK=$HG_REPRO/work
PY=${PYTHON:-python3}

say() { printf '== %s\n' "$*"; }
die() { printf 'error: %s\n' "$*" >&2; exit 1; }

# run CMD...: print the command, run it unless DRY=1.
run() {
    printf '+ %s\n' "$*"
    [[ $DRY == 1 ]] || "$@"
}

# runsh 'COMMAND LINE': like run, for a line that needs the shell (redirections, subshells).
runsh() {
    printf '+ %s\n' "$1"
    [[ $DRY == 1 ]] || bash -c "set -euo pipefail; $1"
}

need_exe() {  # need_exe PATH HINT
    [[ $DRY == 1 || -x $1 ]] || die "$1 not found: $2"
}

need_p2d() { need_exe "$P2D" "persistence2D is built by scripts/setup_external.sh persistence2D (needs the GUDHI headers)"; }
need_hyper2d() { need_exe "$HYPER2D" "hyper2D is built by scripts/setup_external.sh hyperuniform2D"; }

# have_gudhi: true if the Python module gudhi is importable.
have_gudhi() { "$PY" -c 'import gudhi' 2>/dev/null; }

# work_data_init: HG_DATA = a copy of data/ (made once).
work_data_init() {
    [[ $DRY == 1 ]] && return 0
    if [[ ! -d $HG_DATA ]]; then
        mkdir -p "$HG_REPRO"
        cp -a "$REF_DATA" "$HG_DATA"
    fi
}

# purge_outputs STAGE: delete from the work copy the tables of STAGE that the chain regenerates (every spec row that is not
# manual), so that a table that is not produced is reported as missing and not compared with itself.
purge_outputs() {
    local stage=$1 f
    [[ $DRY == 1 ]] && return 0
    while IFS=$'\t' read -r st name mode _rest; do
        [[ $st == "$stage" && $mode != manual ]] && rm -f "$HG_DATA/$stage/$name"
    done < <(grep -v '^#' "$REPRO_DIR/compare_spec.tsv")
    mkdir -p "$HG_DATA/$stage"
}

# sweep results of NAME are in HG_RUNS/NAME/{runs,collect}; several scripts look for HG_RUNS/NAME_results/NAME (the layout of
# an unpacked results archive), so that path is a link to the first.
# (the two B1 sweeps, b1_dense and b1_dilute, share the directory b1_results).
link_results() {
    local name=$1 dir=$1
    [[ $name == b1_* ]] && dir=b1
    [[ $DRY == 1 ]] && { printf '+ ln -s ../%s %s/%s_results/%s\n' "$name" "$HG_RUNS" "$dir" "$name"; return 0; }
    mkdir -p "$HG_RUNS/${dir}_results"
    [[ -e $HG_RUNS/${dir}_results/$name ]] || ln -s "../$name" "$HG_RUNS/${dir}_results/$name"
}

sweep_file() { echo "$SCRIPTS/sweeps/$1.toml"; }
res() { echo "$HG_RUNS/$1"; }          # res NAME: directory of the sweep NAME (runs/, collect/)

# Sets of arrangements of the T1 families that the dense-flow stages use (arr012-arr028 without arr017; 16 per family) and its two
# halves (arr012-arr019: 7, arr020-arr028: 9), as comma-separated globs for scripts/t*/structure.py.
t1_all() { local d=$ARR/t1/rho0.2/$1; echo "$d/*arr01[2-689].obs,$d/*arr02[0-8].obs"; }
t1_a()   { local d=$ARR/t1/rho0.2/$1; echo "$d/*arr01[2-689].obs"; }
t1_b()   { local d=$ARR/t1/rho0.2/$1; echo "$d/*arr02[0-8].obs"; }
