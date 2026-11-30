#!/usr/bin/env bash
# Dilute production reference of stage R1: capture probability of the V traps, fluid over stealthy at equal
# covariates, in the pilot runs at the production contact pair.
#
#   scripts/r1/reference_dilute.sh [WORK]
#
# WORK defaults to $HG_RUNS/r1_ref and must not hold earlier results (it gets pilot_links/, pilot_sites/ and
# pilot_capture.txt). The runs are the stealthy and fluid runs at rho_O = 0.2 of scripts/sweeps/pilot.toml
# ($PILOT_RUNS, default $HG_RUNS/pilot_results/pilot/runs, with trajectories), the arrangements
# $PILOT_ARRAYS (default $HG_RUNS/arrays/pilot/rho0.2). trap_shapes.py finds the rest sites of every arrangement and the
# trapped grains that stopped there; trap_capture.py fits the Poisson models. data/r1/reference_dilute.txt is its
# output; the first line quotes the path of the sites directory as given here, relative to the current directory
# when it lies below it (run from the repository root with the default HG_RUNS to get the published line).
# Needs the executables of the build (bin/traj_convert); N workers with JOBS (default: all cores).
set -euo pipefail
if [[ ${1:-} == -h || ${1:-} == --help ]]; then sed -n 2,15p "$0"; exit 2; fi

root=$(cd "$(dirname "$0")/../.." && pwd)
runs=${HG_RUNS:-$root/runs}
work=${1:-$runs/r1_ref}
pilot=${PILOT_RUNS:-$runs/pilot_results/pilot/runs}
arrays=${PILOT_ARRAYS:-$runs/arrays/pilot/rho0.2}
bin=${HG_BIN:-$root/bin}
[[ ! -e $work/pilot_sites ]] || { echo "$work/pilot_sites exists; give a new WORK" >&2; exit 1; }

mkdir -p "$work/pilot_links"
for d in "$pilot"/stealthy_rho0.2_* "$pilot"/fluid_rho0.2_*; do
    [[ -f $d/trajectories.dat ]] && ln -s "$(readlink -f "$d")" "$work/pilot_links/$(basename "$d")"
done
python3 "$root/scripts/lx_series/trap_shapes.py" --runs "$work/pilot_links" --arrays "$arrays" --out "$work/pilot_sites" \
    --traj-convert "$bin/traj_convert" -j "${JOBS:-$(nproc)}" > /dev/null
sites=$(realpath --relative-to="$PWD" "$work/pilot_sites")
[[ $sites != ../* ]] || sites=$work/pilot_sites
python3 "$root/scripts/lx_series/trap_capture.py" "$sites" --output "$work/pilot_capture.txt" > /dev/null
echo "wrote $work/pilot_capture.txt"
