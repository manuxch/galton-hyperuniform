#!/usr/bin/env bash
# Calibration of the triplet term of separate_traps (stage T6): third obstacles next to a trap holder.
#
#   scripts/t6/calibration.sh [OUT]
#
# Start fluids arr012-arr015 of the matched fluid at rho_O = 0.2 (T1=DIR, default $HG_RUNS/arrays/t1/rho0.2/fluid), 3000 sweeps, seed =
# arrangement index, grain 1.2, K_B = 1 kT per passage closed. Arms: the grid K_T in {+1, +0.5, -0.5, -1} kT per third obstacle
# with mu in {0, 0.12} kT less per trap (8 arms). The arms kept for the stage are tlo (K_T = +0.5, mu = 0.12) and thi (K_T = -0.5, mu = 0).
# Writes OUT/<arm>/*.obs, OUT/structure.txt (scripts/t3/structure.py) and OUT/descriptors.txt (scripts/local/descriptors.py).
# 32 runs of about 13.5 core-minutes each: JOBS (default 12) at a time.
set -euo pipefail
if [[ ${1:-} == -h || ${1:-} == --help ]]; then sed -n 2,9p "$0"; exit 2; fi

root=$(cd "$(dirname "$0")/../.." && pwd)
out=${1:-${HG_RUNS:-$root/runs}/t6_calibration}
t1=${T1:-${HG_RUNS:-$root/runs}/arrays/t1/rho0.2}
pot=${POT:-${HG_DATA:-$root/data}/fluid_control/fluid_rho0.2_chi0.3.pot}
arms=()
for kt in 1 0.5 -0.5 -1; do
    for mu in 0 0.12; do
        arms+=(--arm "kt${kt}_mu${mu}" "--penalty 1:0 --block 1 --triplet $kt --reward $mu")
    done
done
python3 "$root/scripts/calibrate_separate_traps.py" --input "$t1/fluid/fluid_rho0.2_arr01[2-5].obs" --potential "$pot" \
    --out "$out" --grain 1.2 --sweeps "${SWEEPS:-3000}" --jobs "${JOBS:-12}" \
    --reference stealthy "$t1/stealthy-chi0.3/*arr01[2-5].obs" --reference fluid "$t1/fluid/*arr01[2-5].obs" \
    "${arms[@]}" --structure "$out/structure.txt" --descriptors "$out/descriptors.txt"
