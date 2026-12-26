#!/usr/bin/env bash
# Level B of REPRODUCING.md: a reduced check of the whole chain, in minutes on a workstation.
#
#   scripts/reproduce/check_all.sh [--quick] [--keep] [--dir DIR] [--skip-if-no-externals]
#
# What it does (nothing is written under data/; the work is in DIR, a temporary directory unless --dir is given):
#   build      the executables are there and Box2D is 3.2.0 with double-precision positions
#   spec       every table of data/ has a row in the comparison spec
#   arrays     four arrangements regenerated with their generators (stealthy with hyper2D, RSA, triangular and perturbed lattice, of
#              the arr000 of Fig. 1, from the parameters in their headers) and checked against data/manifests/arrays_sha256.tsv, and
#              the stealthy patterns of three more stages (pilot rho 0.2, Lx series Lx/a = 20, matched-fluid control)
#   tables     tables that are reproducible from other tables alone (local development and validation, class means of the dense
#              flow, the table of runs) recomputed and compared with data/
#   figures    scripts/figures/figures.py draws the 17 figures from data/
#   submit     launch.py ... submit --dry-run writes the SLURM batches of a sweep (nothing is submitted)
#   dilute     one arrangement per family (Fig. 1), 200 grains each, run with launch.py and compared with the family means of
#              data/t1/families.dat within their statistical error (check_runs.py dilute)
#   dense      one stealthy and one matched-fluid arrangement at d' = 1.2, feed rate 0.03, 2500 grains (as B1C), compared with the
#              class means of data/dense_flow/classes.dat (check_runs.py dense). Skipped with --quick.
# The runs are single trajectories of a chaotic system: they are checked against the expected tables within their errors, not
# digit by digit. Time: about 5 minutes with 8 cores (--quick: about 1.5 minutes). Exit status 1 if some check fails.
set -uo pipefail

here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
root=$(cd "$here/../.." && pwd)
quick=0
keep=0
skip_noext=0
dir=
while [[ $# -gt 0 ]]; do
    case $1 in
        --quick) quick=1 ;;
        --keep) keep=1 ;;
        --skip-if-no-externals) skip_noext=1 ;;
        --dir) dir=$2; shift ;;
        -h|--help) sed -n 2,24p "${BASH_SOURCE[0]}"; exit 0 ;;
        *) echo "unknown option $1" >&2; exit 2 ;;
    esac
    shift
done
if [[ -z $dir ]]; then
    dir=$(mktemp -d "${TMPDIR:-/tmp}/hg-check.XXXXXX")
    [[ $keep == 1 ]] || trap 'rm -rf "$dir"' EXIT
else
    mkdir -p "$dir"
fi
dir=$(cd "$dir" && pwd)

bin=${HG_BIN:-$root/bin}
hyper2d=${HYPER2D:-$root/external/build/hyperuniform2D/hyper2D}
if [[ $skip_noext == 1 && ! -x $hyper2d ]]; then
    echo "hyper2D not built (scripts/setup_external.sh hyperuniform2D): level B skipped"
    exit 77
fi
jobs=${JOBS:-$(nproc)}
py=${PYTHON:-python3}
export HG_BIN=$bin HG_RUNS=$dir/runs HG_FIGURES=$dir/figures
export HG_BIN_STATIC=$bin     # the sweeps of this check run the executables of the build
mkdir -p "$dir/runs" "$dir/work"

fails=()
step() {  # step NAME CMD...: run CMD, record the result
    local name=$1 t0=$SECONDS
    shift
    printf '\n== %s\n' "$name"
    if "$@"; then
        printf -- '-- %s: ok (%d s)\n' "$name" $((SECONDS - t0))
    else
        printf -- '-- %s: FAILED (%d s)\n' "$name" $((SECONDS - t0))
        fails+=("$name")
    fi
}

# ---- build ---------------------------------------------------------------------------------------------------------------------
check_build() {
    local e
    for e in hyperGalton2D galton_stats array_stats make_fluid make_lattice make_rsa separate_traps traj_convert; do
        [[ -x $bin/$e ]] || { echo "$bin/$e not found: build first (cmake -S . -B build && cmake --build build -j)"; return 1; }
    done
    local v
    v=$("$bin/hyperGalton2D" --version) && echo "$v" && grep -q 'Box2D 3.2.0 (double)' <<< "$v"
}
step build check_build

check_externals() {
    if [[ ! -x $hyper2d ]]; then
        echo "hyper2D not built: scripts/setup_external.sh hyperuniform2D"
        "$root/scripts/setup_external.sh" hyperuniform2D || return 1
    fi
    [[ -x $hyper2d ]]
}
step externals check_externals

# ---- tables of data/ -------------------------------------------------------------------------------------------------------------
step spec "$py" "$here/compare_data.py" --check-spec

# ---- arrangements ----------------------------------------------------------------------------------------------------------------
# verify_set STAGE RELDIR FILE...: the files, mirrored under DIR/verify/STAGE/RELDIR, against the manifest (stage, name, hash).
verify_set() {
    local stage=$1 rel=$2
    shift 2
    mkdir -p "$dir/verify/$stage/$rel"
    cp "$@" "$dir/verify/$stage/$rel/"
    "$py" "$root/scripts/tables/array_manifest.py" verify "$dir/verify/$stage" --stage "$stage"
}

# stealthy NAME INFILE REALIZATIONS: hyper2D on the parameter file of the repository, with fewer realizations, into work/NAME.
stealthy() {
    local name=$1 in=$2 n=$3
    mkdir -p "$dir/work/$name"
    sed "s/^realizations:.*/realizations: $n/" "$in" > "$dir/work/$name.in"
    (cd "$dir/work/$name" && "$hyper2d" "$dir/work/$name.in" > hyper2d.log 2>&1)
}

# check_stealthy STAGE RELDIR FILE...: like verify_set. The minimisation that gives the stealthy patterns does not end in the same digits on
# every processor; a pattern that differs from the manifest passes if it is stealthy and has the first-neighbour distance of the ensemble.
check_stealthy() {
    local status=0 f
    verify_set "$@" || status=$?
    [[ $status == 3 ]] || return "$status"
    shift 2
    echo "not bit-identical on this processor: checking the structure instead"
    for f in "$@"; do
        "$bin/array_stats" --voids 10 --radii 2 --windows 10 --kmax 2 --gr-rmax 1 "$f" | awk -v f="$(basename "$f")" '
            $2 == "S_mask_max:" { s = $3 }  $2 == "nn_mean_over_a:" { d = $3 }
            END { ok = s != "" && s < 1e-10 && d > 0.72 && d < 0.77; print (ok ? "ok" : "BAD") "  " f ": S(k) <= " s " for k < K, <r_1>/a = " d; exit !ok }' || return 1
    done
}

check_arrays() {
    local f=$root/data/figure1 w=$dir/work
    # Fig. 1 arrangements (rho_O = 0.2, arr000), generators with the parameters of their headers
    stealthy pilot02 "$root/scripts/pilot/stealthy_rho0.2.in" 1 || return 1
    check_stealthy pilot rho0.2/stealthy "$w"/pilot02/stealthy_rho0.2_*arr000.obs || return 1
    mkdir -p "$w/gen"
    "$bin/make_rsa" --lx 319.57391808 --ly 74.9122461052 --n 4788 --radius 0.2 --seed 1 --output "$w/gen/rsa_rho0.2_arr000.obs" >/dev/null || return 1
    "$bin/make_lattice" --spacing 2.40281141413 --radius 0.2 --columns 133 --rows 36 --output "$w/gen/lattice_rho0.2_arr000.obs" >/dev/null || return 1
    "$bin/make_lattice" --spacing 2.40281141413 --radius 0.2 --columns 133 --rows 36 --perturb disk:0.804237763081 --seed 1 \
        --output "$w/gen/perturbed-matchv_rho0.2_arr000.obs" >/dev/null || return 1
    local fam
    for fam in rsa lattice perturbed-matchv; do
        verify_set t1 "rho0.2/$fam" "$w/gen/${fam}_rho0.2_arr000.obs" || return 1
    done
    # the same arrangements are the ones distributed in data/figure1: same body hash
    for fam in rsa lattice perturbed-matchv; do
        cmp -s <(grep '^# sha256_body' "$w/gen/${fam}_rho0.2_arr000.obs") <(grep '^# sha256_body' "$f/${fam}_rho0.2_arr000.obs") ||
            { echo "$fam: regenerated body differs from data/figure1"; return 1; }
    done
    # stealthy patterns of two more stages (hyper2D, a few seconds)
    stealthy lx20 "$root/scripts/lx_series/stealthy_Lx20.in" 2 || return 1
    check_stealthy lx_series stealthy_Lx20 "$w"/lx20/stealthy_rho0.2_*.obs || return 1
    stealthy fc "$root/scripts/fluid_control/stealthy_continuum.in" 2 || return 1
    check_stealthy fluid_control stealthy "$w"/fc/stealthy_rho0.2_*.obs || return 1
}
step arrays check_arrays

# ---- tables that follow from other tables ---------------------------------------------------------------------------------------------
check_tables() {
    cp -a "$root/data" "$dir/data" || return 1
    rm -f "$dir/data/local/development.txt" "$dir/data/local/validation.txt" \
          "$dir/data/dense_flow/classes.dat"
    HG_DATA="$dir/data" "$py" "$root/scripts/dense_flow/tables.py" --classes-only --output-dir "$dir/data/dense_flow" >/dev/null || return 1
    "$py" "$root/scripts/tables/make_runs_table.py" >/dev/null || return 1
    "$py" "$root/scripts/local/analyze.py" --data "$dir/data/local" --output "$dir/data/local/development.txt" >/dev/null || return 1
    "$py" "$root/scripts/local/analyze.py" --data "$dir/data/local" --validate --output "$dir/data/local/validation.txt" >/dev/null || return 1
    "$py" "$here/compare_data.py" --stage local --new "$dir/data" --only development.txt validation.txt &&
    "$py" "$here/compare_data.py" --stage dense_flow --new "$dir/data" --only classes.dat
}
step tables check_tables

check_figures() {
    "$py" "$root/scripts/figures/figures.py" --out "$dir/figures" >/dev/null || return 1
    local n
    n=$(find "$dir/figures" \( -name '*.pdf' -o -name '*.png' \) -size +5k | wc -l)
    echo "$n figures drawn"
    [[ $n -eq 17 ]]
}
step figures check_figures

# ---- sweeps ----------------------------------------------------------------------------------------------------------------------
# write_sweep FILE OUTPUT GLOB [KEY = VALUE ...]: a small sweep, one seed per arrangement, with the settings of the paper's sweeps.
write_sweep() {
    local file=$1 output=$2 glob=$3 fixed=$4 sweep=
    [[ -n ${5:-} ]] && sweep=$'\n[sweep]\n'$5$'\n'
    cat > "$file" <<EOF
base = "$root/examples/params.in"
output = "$output"
binary = "$bin/hyperGalton2D"
galton_stats = "$bin/galton_stats"

[arrays]
files = ["$glob"]
seeds_per_array = 1
seed_base = 1

[fixed]
$fixed
$sweep
[slurm]
template = "$root/scripts/slurm/submit.tpl"
partition = "general"
time = "24:00:00"
mem_per_cpu = "512M"
max_array = 1001
runs_per_task = 1
max_running = 0
EOF
}

DILUTE_FIXED='n_grains = 200
max_time = 2000
sample_depths = [5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70]
trajectory_format = "columnar"'

check_submit() {
    write_sweep "$dir/work/submit.toml" "$dir/work/submit_out" "$root/data/figure1/*.obs" "$DILUTE_FIXED" || return 1
    "$py" "$root/scripts/launch.py" "$dir/work/submit.toml" submit --dry-run || return 1
    ls "$dir"/work/submit_out/batches/*/submit.sh >/dev/null &&
    ls "$dir"/work/submit_out/batches/*/tasks.txt >/dev/null
}
step submit check_submit

check_dilute() {
    write_sweep "$dir/work/dilute.toml" "$dir/work/dilute" "$root/data/figure1/*.obs" "$DILUTE_FIXED" || return 1
    "$py" "$root/scripts/launch.py" "$dir/work/dilute.toml" local -j "$jobs" || return 1
    "$py" "$root/scripts/launch.py" "$dir/work/dilute.toml" collect >/dev/null || return 1
    "$py" "$here/check_runs.py" dilute "$dir/work/dilute/collect"
}
step dilute check_dilute

check_dense() {
    mkdir -p "$dir/work/dense_arr"
    "$py" "$root/scripts/s1/rescale_arrays.py" "$root/data/figure1/stealthy-chi0.3_rho0.2_arr000.obs" \
        "$root/data/figure1/fluid_rho0.2_arr000.obs" --out "$dir/work/dense_arr" --size 1.2 >/dev/null || return 1
    local fixed='mode = "dense"
n_grains = 2500
n_live = 2500
max_time = 1000
rest_window = 20
rest_speed = 0.001
quiet_window = 200
restitution_grain = 0.5
friction_grain = 0.3
trajectory_format = "columnar"
state_file = "state.dat"'
    write_sweep "$dir/work/dense.toml" "$dir/work/dense" "$dir/work/dense_arr/d1.2/*.obs" "$fixed" 'feed_rate = [0.03]' || return 1
    "$py" "$root/scripts/launch.py" "$dir/work/dense.toml" local -j "$jobs" || return 1
    "$py" "$here/check_runs.py" dense "$dir/work/dense/runs"
}
if [[ $quick == 1 ]]; then echo; echo "== dense: skipped (--quick)"; else step dense check_dense; fi

printf '\n'
if [[ ${#fails[@]} -eq 0 ]]; then
    echo "check_all: all checks passed ($SECONDS s)"
    exit 0
fi
echo "check_all: FAILED: ${fails[*]}"
exit 1
