#!/usr/bin/env bash
# Fit of the matched-fluid potential to a set of reference patterns, in two stages:
#   1. IBI from the potential of mean force (fast, coarse);
#   2. inverse Monte Carlo from there (Newton steps; converges at short range, where IBI stalls).
# Both stages run independent chains in parallel threads. The number of chains (CHAINS, default 12)
# enters the result, so it is fixed here instead of following the number of hardware threads.
#
#   scripts/fit_fluid.sh OUT_DIR REF.obs [REF.obs ...]
#
# Writes OUT_DIR/stage1.pot, OUT_DIR/fluid.pot (the potential to reuse), the logs, and one fluid
# pattern OUT_DIR/fluid_fit.obs. Realizations then come from
#   bin/make_fluid --chains 1 --reference REF.obs --potential OUT_DIR/fluid.pot --final-sweeps 20000 --seed S --output F.obs
# About 70 min on 12 threads (6 cores) for 4900 points.
set -euo pipefail
if [[ $# -lt 2 || $1 == -h || $1 == --help ]]; then sed -n 2,13p "$0"; exit 2; fi

OUT=$1
shift
BIN=${HG_BIN:-$(cd "$(dirname "$0")/.." && pwd)/bin}
CHAINS=${CHAINS:-12}
mkdir -p "$OUT"
refs=()
for f in "$@"; do refs+=(--reference "$f"); done

"$BIN/make_fluid" "${refs[@]}" --chains "$CHAINS" --alpha 1 --iterations 60 --samples 20 --between 50 \
    --output "$OUT/stage1.obs" --potential-out "$OUT/stage1.pot" 2> "$OUT/stage1.log"
"$BIN/make_fluid" "${refs[@]}" --chains "$CHAINS" --start "$OUT/stage1.pot" --imc --alpha 0.7 --iterations 20 --samples 50 \
    --between 200 --output "$OUT/fluid_fit.obs" --potential-out "$OUT/fluid.pot" 2> "$OUT/stage2.log"
tail -n 1 "$OUT/stage1.log" "$OUT/stage2.log"
