#!/usr/bin/env bash
# Exploratory DLD pilot of stage S1: one sheared square lattice per shift epsilon, one run per grain
# size (200 grains, seed 7), and its table.
#
#   scripts/s1/pilot_dld.sh [OUT]
#
# OUT defaults to $HG_RUNS/s1_pilot. For each (epsilon, d') of the pilot it writes
#   OUT/base/dld_eps<e>.obs       lattice: spacing = rows = 5^(1/2), R = 0.2, 143 x 34, row shift e a
#   OUT/arrays/d<d'>/...obs       the lattice divided by d' (scripts/s1/rescale_arrays.py)
#   OUT/runs/dld_eps<e>_d<d'>/    run: examples/params.in with 200 grains, seed 7, max_time 2000
# and compiles data/s1/pilot_dld.txt with scripts/s1/pilot_dld.py. About 3 s per run, run JOBS (default 4) at a time:
# 40 runs of 3 s.
# Needs the executables of the build (bin/). Each run is bit-identical to the archived one with the same binary.
set -euo pipefail
if [[ ${1:-} == -h || ${1:-} == --help ]]; then sed -n 2,15p "$0"; exit 2; fi

root=$(cd "$(dirname "$0")/../.." && pwd)
out=${1:-${HG_RUNS:-$root/runs}/s1_pilot}
bin=${HG_BIN:-$root/bin}
jobs=${JOBS:-4}
mkdir -p "$out/base" "$out/arrays" "$out/runs"

# epsilon:sizes of the runs that were made
plan=(
  "0.1:0.4 0.6 0.8 1.0 1.2 1.4 1.6 1.7"
  "0.15:0.6 1.0 1.2 1.4 1.6 1.7"
  "0.2:0.6 1.0 1.2 1.4 1.6 1.7"
  "0.25:0.4 0.6 0.8 1.0 1.2 1.4 1.6 1.7"
  "0.3:0.6 1.0 1.2 1.4 1.6 1.7"
  "0.4:0.6 1.0 1.2 1.4 1.6 1.7"
)
a=2.23606797749979   # 5^(1/2): square array at rho_O = 0.2
tasks=()
for entry in "${plan[@]}"; do
    e=${entry%%:*}
    base=$out/base/dld_eps$e.obs
    [[ -f $base ]] || "$bin/make_lattice" --spacing "$a" --radius 0.2 --columns 143 --rows 34 --row-spacing "$a" \
        --row-shift "$e" --created 2026-11-12 --output "$base" > /dev/null
    for d in ${entry#*:}; do
        name=dld_eps${e}_d$d
        if [[ $d == 1.0 ]]; then arr=$base; else
            python3 "$root/scripts/s1/rescale_arrays.py" --out "$out/arrays" "$base" --size "$d" > /dev/null
            arr=$out/arrays/d$d/dld_eps${e}_d$d.obs
        fi
        mkdir -p "$out/runs/$name"
        sed -e "s|^obstacle_file:.*|obstacle_file: $arr|" -e 's/^n_grains:.*/n_grains: 200/' -e 's/^seed:.*/seed: 7/' \
            -e "s|^output_dir:.*|output_dir: $out/runs/$name|" "$root/examples/params.in" > "$out/runs/$name/p.in"
        tasks+=("$out/runs/$name")
    done
done
printf '%s\n' "${tasks[@]}" | xargs -P "$jobs" -I{} bash -c "cd {} && '$bin/hyperGalton2D' p.in > out.txt 2>&1"
python3 "$root/scripts/s1/pilot_dld.py" --runs "$out/runs"
