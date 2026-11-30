#!/usr/bin/env bash
# Calibration of the narrow-pair term of separate_traps (stage T8).
#
#   scripts/t8/calibration.sh [OUT]
#
# Start fluids: arr030-arr033 of the T7 fluids (T7=DIR, default $HG_RUNS/arrays/t7/fluid), 3000 sweeps, seed = arrangement index,
# grain 1.2, the arm tlo of T6 (K_B = 1, K_T = 0.5, 0.12 kT less per trap) plus K_N kT per pair of obstacles with a free gap in
# [d', 1.5 d'): K_N = 0.02, 0.04, 0.05, 0.06, 0.5, 1, 2, 4, and the variant K_N = 0.06 with 0.08 kT less per trap (9 arms; the stage
# adopted K_N = 0.05 with 0.10 per trap). Reference rows: the stealthy and tlo arrangements of the same indices (T7).
# Writes OUT/<arm>/*.obs, OUT/structure.txt and OUT/descriptors.txt (the narrow pairs per obstacle of each arm are its `narrow`
# column). 36 runs of about 13.5 core-minutes each: JOBS (default 12) at a time.
set -euo pipefail
if [[ ${1:-} == -h || ${1:-} == --help ]]; then sed -n 2,11p "$0"; exit 2; fi

root=$(cd "$(dirname "$0")/../.." && pwd)
out=${1:-${HG_RUNS:-$root/runs}/t8_calibration}
t7=${T7:-${HG_RUNS:-$root/runs}/arrays/t7}
pot=${POT:-${HG_DATA:-$root/data}/fluid_control/fluid_rho0.2_chi0.3.pot}
base="--penalty 1:0 --block 1 --triplet 0.5"
arms=()
for kn in 0.02 0.04 0.05 0.06 0.5 1 2 4; do
    arms+=(--arm "tnr$kn" "$base --narrow $kn --reward 0.12")
done
arms+=(--arm tnr0.06_mu0.08 "$base --narrow 0.06 --reward 0.08")
python3 "$root/scripts/calibrate_separate_traps.py" --input "$t7/fluid/fluid_rho0.2_arr03[0-3].obs" --potential "$pot" \
    --out "$out" --grain 1.2 --sweeps "${SWEEPS:-3000}" --jobs "${JOBS:-12}" \
    --reference stealthy "$t7/stealthy/*arr03[0-3].obs" --reference tlo "$t7/tlo/*arr03[0-3].obs" \
    "${arms[@]}" --structure "$out/structure.txt" --descriptors "$out/descriptors.txt"
