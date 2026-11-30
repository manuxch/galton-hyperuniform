#!/usr/bin/env bash
# Single against double precision of the Box2D positions.
#
#   scripts/calibration/precision_check.sh BUILD_DOUBLE BUILD_SINGLE [OUTPUT]
#
# BUILD_DOUBLE: the build tree of this repository (default build/). BUILD_SINGLE: another build tree made against a
# single-precision Box2D 3.2.0, for example
#   cmake -S . -B build-single -DCMAKE_BUILD_TYPE=Release -DBOX2D_ROOT=<Box2D source> -DBOX2D_BUILD_DIR=<its single-precision
#         build tree> -DHYPERGALTON_ALLOW_SINGLE=ON -DHG_BIN_DIR=$PWD/bin-single
#   cmake --build build-single -j
# (or, with network, -DBOX2D_DOUBLE_PRECISION=OFF without BOX2D_ROOT). The single build must not overwrite bin/. Both builds
# run the translation-invariance check of tests/test_board.cpp (two copies of a board shifted by Lx/2 and the same grain
# trajectories: the worst separation of the copies over 8000 steps) and the free fall of tests/test_simulation.cpp, and the
# script prints the rounding of a float x coordinate against the displacement of a grain in one step (time step 0.001).
# In single precision those two tests report failures: that is the result. Writes OUTPUT (default
# data/calibration/precision_check.txt). The cost of double precision per grain-step is measured with scripts/bench_precision.sh
# (more than ten minutes of CPU, not run here).
set -uo pipefail
if [[ ${1:-} == -h || ${1:-} == --help ]]; then sed -n 2,17p "$0"; exit 2; fi

root=$(cd "$(dirname "$0")/../.." && pwd)
dbl=$(realpath "${1:-$root/build}")
sgl=$(realpath "${2:?need BUILD_SINGLE}")
out=${3:-${HG_DATA:-$root/data}/calibration/precision_check.txt}
params=$root/examples/params.in
obs=$root/examples/example_obstacles.obs
mkdir -p "$(dirname "$out")"
{
    echo "# Single against double precision of the Box2D positions (tests/test_board.cpp and tests/test_simulation.cpp)"
    for b in double single; do
        d=$dbl; [[ $b == single ]] && d=$sgl
        board=$(cd /tmp && "$d/tests/test_board" "$params" "$obs" 2>&1 || true)
        sim=$(cd /tmp && "$d/tests/test_simulation" "$params" "$obs" 2>&1 || true)
        echo "$b: $(grep -m1 'translation invariance' <<< "$board")"
        echo "$b: $(grep -m1 '^free fall' <<< "$sim")"
        echo "$b: $(grep -c 'CHECK failed' <<< "$board$sim") failed checks"
    done
    python3 - <<'PY'
import numpy as np
for x in (30.0, 300.0):
    half = float(np.spacing(np.float32(x))) / 2
    print(f'# float32 at x = {x:g}: spacing {2 * half:.3e}, half of it {half:.3e}')
    for v in (1.0, 0.1):
        print(f'#   rounding of x, at most {100 * half / (v * 1e-3):.1f} % of the displacement of one step at speed {v:g} (time step 0.001)')
PY
} | tee "$out"
