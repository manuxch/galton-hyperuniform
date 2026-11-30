#!/usr/bin/env bash
# Calibration of the block term of separate_traps (stage T5): two arms that move `block` in opposite directions.
#
#   scripts/t5/calibration.sh [OUT]
#
# Start fluids arr012-arr015 of the matched fluid at rho_O = 0.2 (T1=DIR, default $HG_RUNS/arrays/t1/rho0.2/fluid), 3000 sweeps,
# seed = arrangement index, grain 1.2. Arms: blo (K = +1 kT per passage a trapped grain closes, 0.12 kT less per trap: block about
# that of the stealthy arrangements) and bhi (K = -0.5, mu = -0.1: block about 50 % above the fluid's). The trial values that led to
# them were not kept: this runs the chosen arms. Writes OUT/<arm>/*.obs, OUT/structure.txt (scripts/t3/structure.py) and
# OUT/descriptors.txt (scripts/local/descriptors.py). 8 runs of about 13.5 core-minutes each: JOBS (default 8) at a time.
set -euo pipefail
if [[ ${1:-} == -h || ${1:-} == --help ]]; then sed -n 2,10p "$0"; exit 2; fi

root=$(cd "$(dirname "$0")/../.." && pwd)
out=${1:-${HG_RUNS:-$root/runs}/t5_calibration}
t1=${T1:-${HG_RUNS:-$root/runs}/arrays/t1/rho0.2}
pot=${POT:-${HG_DATA:-$root/data}/fluid_control/fluid_rho0.2_chi0.3.pot}
python3 "$root/scripts/calibrate_separate_traps.py" --input "$t1/fluid/fluid_rho0.2_arr01[2-5].obs" --potential "$pot" \
    --out "$out" --grain 1.2 --sweeps "${SWEEPS:-3000}" --jobs "${JOBS:-8}" \
    --reference stealthy "$t1/stealthy-chi0.3/*arr01[2-5].obs" --reference fluid "$t1/fluid/*arr01[2-5].obs" \
    --arm blo "--penalty 1:0 --block 1 --reward 0.12" --arm bhi "--penalty 1:0 --block -0.5 --reward -0.1" \
    --structure "$out/structure.txt" --descriptors "$out/descriptors.txt"
