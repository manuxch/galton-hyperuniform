#!/usr/bin/env bash
# Calibration of separate_traps for the stage with separated traps: three penalty sets and several rewards.
#
#   scripts/t3/calibration.sh [OUT]
#
# Start fluids: arr012-arr015 of the matched fluid at rho_O = 0.2 (T1=DIR, default $HG_RUNS/arrays/t1/rho0.2/fluid), 1000 sweeps, seed = the
# arrangement index, grain 1.2. Penalty sets (kT per pair of V traps closer than r grain diameters, r:kT):
#   A 1.25:4,2.5:0.3    B 1.5:4,2.5:0.3    C 1.5:3,2.5:0.15
# with rewards (kT less per trap) of 0.05 to 1.0. Reference rows: the stealthy and fluid arr012-arr019 of the same files.
# Writes OUT/<arm>/*.obs and OUT/calibration.txt (the structure table, as data/t3/calibration.txt without its first
# header lines). SWEEPS=n changes the number of sweeps. 52 runs of 1000 sweeps, about 4.5 core-minutes each: JOBS (default 12) at a time.
set -euo pipefail
if [[ ${1:-} == -h || ${1:-} == --help ]]; then sed -n 2,11p "$0"; exit 2; fi

root=$(cd "$(dirname "$0")/../.." && pwd)
out=${1:-${HG_RUNS:-$root/runs}/t3_calibration}
t1=${T1:-${HG_RUNS:-$root/runs}/arrays/t1/rho0.2}
pot=${POT:-${HG_DATA:-$root/data}/fluid_control/fluid_rho0.2_chi0.3.pot}
declare -A pen=([A]=1.25:4,2.5:0.3 [B]=1.5:4,2.5:0.3 [C]=1.5:3,2.5:0.15)
arms=()
for spec in A:0.05 A:0.1 A:0.15 A:0.3 A:0.6 A:1.0 B:0.3 B:0.6 B:1.0 C:0.3 C:0.6 C:1.0; do
    arms+=(--arm "${spec%%:*}_${spec#*:}" "--penalty ${pen[${spec%%:*}]} --reward ${spec#*:}")
done
python3 "$root/scripts/calibrate_separate_traps.py" --input "$t1/fluid/fluid_rho0.2_arr01[2-5].obs" --potential "$pot" \
    --out "$out" --grain 1.2 --sweeps "${SWEEPS:-1000}" --jobs "${JOBS:-12}" \
    --reference stealthy "$t1/stealthy-chi0.3/*arr01[2-9].obs" --reference fluid "$t1/fluid/*arr01[2-9].obs" \
    "${arms[@]}" --structure "$out/calibration.txt"
