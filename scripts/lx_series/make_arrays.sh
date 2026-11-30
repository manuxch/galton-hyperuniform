#!/usr/bin/env bash
# Arrangements of the Lx-series pilot: 100 stealthy patterns (hyper2D) and 100 matched fluids per
# box width Lx/a = 20, 40, 80, 160 (a = rho_O^(-1/2)) at rho_O = 0.2.
#
#   scripts/lx_series/make_arrays.sh [OUT]
#
# OUT defaults to $HG_RUNS/arrays/lx_series (runs/arrays/lx_series). It writes, per width q,
# OUT/stealthy_Lx<q>/ (hyper2D, scripts/lx_series/stealthy_Lx<q>.in, seeds 20000.., 40000.., 80000.., 160000..)
# and OUT/Lx<q>/rho0.2/{stealthy,fluid}/ (scripts/pilot/make_arrays.py: the fluid of the potential in
# data/fluid_control). The stealthy patterns take ~0.6 core-hours in all; the fluids are the long part.
# Needs the executables of the build (bin/) and hyper2D (scripts/setup_external.sh, or HYPER2D=...).
set -euo pipefail
if [[ ${1:-} == -h || ${1:-} == --help ]]; then sed -n 2,11p "$0"; exit 2; fi

root=$(cd "$(dirname "$0")/../.." && pwd)
out=${1:-${HG_RUNS:-$root/runs}/arrays/lx_series}
hyper2d=${HYPER2D:-$root/external/build/hyperuniform2D/hyper2D}
data=${HG_DATA:-$root/data}
[[ -x $hyper2d ]] || { echo "hyper2D not found: $hyper2d (scripts/setup_external.sh, or set HYPER2D)" >&2; exit 1; }

for q in 20 40 80 160; do
    mkdir -p "$out/stealthy_Lx$q"
    (cd "$out/stealthy_Lx$q" && "$hyper2d" "$root/scripts/lx_series/stealthy_Lx$q.in")
    "$root/scripts/pilot/make_arrays.py" --rho 0.2 --stealthy "$out/stealthy_Lx$q" --out "$out/Lx$q" \
        --potential "$data/fluid_control/fluid_rho0.2_chi0.3.pot" --classes fluid
done
