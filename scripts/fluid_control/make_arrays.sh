#!/usr/bin/env bash
# Matched-fluid control at rho_O = 0.2: the stealthy patterns, the fitted potential and twelve control
# fluids, with the structural statistics (array_stats) of all of them.
#
#   scripts/fluid_control/make_arrays.sh [OUT]
#
# OUT defaults to $HG_RUNS/arrays/fluid_control (runs/arrays/fluid_control). Writes
#   OUT/stealthy/   eight stealthy patterns (hyper2D, scripts/fluid_control/stealthy_continuum.in, seed 2026)
#   OUT/fit/        with FIT=1: the fit of the potential (scripts/fit_fluid.sh, about 70 min on 12 threads)
#   OUT/fluid/      fl_S.obs, S = 21..32: make_fluid from the first stealthy pattern, 20000 final sweeps,
#                   with the potential POT (default: data/fluid_control/fluid_rho0.2_chi0.3.pot, or OUT/fit/fluid.pot
#                   with FIT=1)
#   OUT/*/*.stats   array_stats --grain 0.4,0.6,...,2.4 of every pattern
# The tables data/fluid_control/{summary,gr,sk}.dat are compiled from the .stats files of OUT/stealthy and OUT/fluid:
#   scripts/fluid_control/tables.py OUT/stealthy OUT/fluid
# Needs the executables of the build (bin/) and hyper2D (scripts/setup_external.sh, or HYPER2D=...).
set -euo pipefail
if [[ ${1:-} == -h || ${1:-} == --help ]]; then sed -n 2,16p "$0"; exit 2; fi

root=$(cd "$(dirname "$0")/../.." && pwd)
out=${1:-${HG_RUNS:-$root/runs}/arrays/fluid_control}
bin=${HG_BIN:-$root/bin}
hyper2d=${HYPER2D:-$root/external/build/hyperuniform2D/hyper2D}
pot=${POT:-${HG_DATA:-$root/data}/fluid_control/fluid_rho0.2_chi0.3.pot}
[[ -x $hyper2d ]] || { echo "hyper2D not found: $hyper2d (scripts/setup_external.sh, or set HYPER2D)" >&2; exit 1; }

mkdir -p "$out/stealthy" "$out/fluid"
(cd "$out/stealthy" && "$hyper2d" "$root/scripts/fluid_control/stealthy_continuum.in")
patterns=("$out"/stealthy/stealthy_*.obs)
if [[ ${FIT:-0} == 1 ]]; then
    "$root/scripts/fit_fluid.sh" "$out/fit" "${patterns[@]}"
    pot=$out/fit/fluid.pot
fi
for s in $(seq 21 32); do
    "$bin/make_fluid" --reference "${patterns[0]}" --potential "$pot" --final-sweeps 20000 --seed "$s" \
        --output "$out/fluid/fl_$s.obs"
done
grains=0.4,0.6,0.8,1,1.2,1.4,1.6,1.8,2,2.2,2.4
for f in "${patterns[@]}" "$out"/fluid/fl_*.obs; do
    "$bin/array_stats" --grain "$grains" "$f" --output "${f%.obs}.stats"
done
