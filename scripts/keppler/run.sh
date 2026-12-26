#!/usr/bin/env bash
# Runs of the Keppler board: ten repetitions (1000 grains each) of the base configuration and of its four variants, on this machine.
#
#   scripts/keppler/run.sh [OUT] [JOBS]        OUT defaults to $HG_RUNS/keppler (runs/keppler), JOBS to the number of cores
#
# Writes OUT/<configuration>/s<seed>/ (params.in, obstacle and shapes files, log.out, trajectories.dat, state.dat, bins.dat). A run whose bins.dat
# is complete is skipped. Cost: about 90 s of one core per run, 1.2 core-hours in all. Analysis: scripts/keppler/analyze.py.
#
#   configuration   seeds          make_inputs.py options
#   base            10001-10010    (defaults: hopper filled behind a gate; geometry of the plan)
#   narrow, wide    20101-, 20111- --edge narrow | wide: geometry of the edge bins at the limits of its uncertainty
#   pour2, pour20   20201-, 20301- --load pour --feed 2 | 20: no gate, the grains leave while the hopper is loaded
set -euo pipefail
root=$(cd "$(dirname "$0")/../.." && pwd)
if [[ ${1:-} == --one ]]; then
    read -r out name seed opts <<< "$2"
    d=$out/$name/s$seed
    if [[ -f $d/bins.dat ]] && (( $(grep -vc '^#' "$d/bins.dat") == 1000 )); then exit 0; fi
    # shellcheck disable=SC2086
    "${PYTHON:-python3}" "$root/scripts/keppler/make_inputs.py" "$d" --seed "$seed" $opts > /dev/null
    cd "$d" && "${HG_BIN:-$root/bin}/hyperGalton2D" params.in > /dev/null 2>&1 && echo "$name s$seed done"
    exit
fi
[[ ${1:-} == -h || ${1:-} == --help ]] && { sed -n 2,14p "$0"; exit 0; }
out=$(realpath -m "${1:-${HG_RUNS:-$root/runs}/keppler}")
{
    for i in {0..9}; do
        echo "$out base $((10001 + i))"
        echo "$out narrow $((20101 + i)) --edge narrow"
        echo "$out wide $((20111 + i)) --edge wide"
        echo "$out pour2 $((20201 + i)) --load pour --feed 2"
        echo "$out pour20 $((20301 + i)) --load pour --feed 20"
    done
} | xargs -P "${2:-$(nproc)}" -d '\n' -I{} "$0" --one {}
