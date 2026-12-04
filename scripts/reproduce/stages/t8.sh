STAGE_DESC="T8: do the narrow obstacle pairs explain the piling gap left by block and triplets? 96 arrangements per class; the g(r) of the matched fluid (Sec. IV.D, Supplement S4)"
STAGE_SWEEPS=(t8)
STAGE_ARRAYS=1
STAGE_NEEDS="t7 (arrangements arr030-077 and runs)"

# 48 new stealthy, fluid and tlo and 96 tnr (separate_traps --narrow): ~63.6 core-hours of generation, of which the calibration
# (step calib) is 28.5; also writes scripts/sweeps/t8.toml (identical to the tracked one).
stage_arrays() {
    need_hyper2d
    run "$PY" "$SCRIPTS/t8/make_arrays.py" --out "$ARR/t8" --jobs "$JOBS"
}

# Calibration of the narrow-pair term (36 runs of 13.5 core-minutes). The refits of the potential (table imc_residual.txt, ~6 core-hours)
# are not part of the chain: scripts/t8/imc_residual.py tabulates them from the potential files that make_fluid writes.
stage_calib() {
    run "$SCRIPTS/t8/calibration.sh" "$WORK/t8_calib"
}

stage_analyse() {
    local d=$HG_DATA/t8 t7 t8
    t7=$(res t7)/runs
    t8=$(res t8)/runs
    runsh "'$PY' '$SCRIPTS/t8/gr_compare.py' '$ARR/t7/stealthy/*.obs' '$ARR/t7/fluid/*.obs' --jobs $JOBS > '$d/gr_fluid_vs_stealthy.txt'"
    run "$PY" "$SCRIPTS/t6/structure.py" --output "$d/structure.txt" --jobs "$JOBS" \
        --class stealthy "$ARR/t8/stealthy/*.obs" --class fluid "$ARR/t8/fluid/*.obs" --class tlo "$ARR/t8/tlo/*.obs" \
        --class tnr "$ARR/t8/tnr/*.obs"
    run "$PY" "$SCRIPTS/t8/confirm.py" --t7 "$t7" --t8 "$t8" --arrays "$ARR/t8" --output "$d/confirm.txt"
    run "$PY" "$SCRIPTS/t8/tables.py" --t7 "$t7" --t8 "$t8" --arrays "$ARR/t8" --jobs "$JOBS" --output "$d/piles.dat"
}
