STAGE_DESC="T3: matched fluid with the V traps of its arrangement moved apart (Sec. IV.B, Table IV)"
STAGE_SWEEPS=(t3)
STAGE_ARRAYS=1
STAGE_NEEDS="t1 (arrangements), b1c (runs)"

# 32 separate_traps runs of 3000 sweeps, ~3.8 core-hours in all; also writes scripts/sweeps/t3.toml (identical to the tracked one).
stage_arrays() {
    run "$PY" "$SCRIPTS/t3/make_arrays.py" --out "$ARR/t3" --t1 "$ARR/t1/rho0.2" --jobs "$JOBS"
}

# The calibration of the penalty and reward (52 runs of 1000 sweeps, ~2 core-hours in the ledger); the stage uses the constants chosen in make_arrays.py.
stage_calib() {
    run "$SCRIPTS/t3/calibration.sh" "$WORK/t3_calib"
    run cp "$WORK/t3_calib/calibration.txt" "$HG_DATA/t3/calibration.txt"
}

stage_analyse() {
    local d=$HG_DATA/t3 b1c t3
    b1c=$(res b1c)/runs
    t3=$(res t3)/runs
    run "$PY" "$SCRIPTS/t3/structure.py" --grain 1.2 --output "$d/structure.txt" \
        --class stealthy "$(t1_all stealthy-chi0.3)" --class fluid "$(t1_all fluid)" --class sep "$ARR/t3/sep/*.obs" \
        --class fluid_a "$(t1_a fluid)" --class fluid_b "$(t1_b fluid)" \
        --class stealthy_a "$(t1_a stealthy-chi0.3)" --class stealthy_b "$(t1_b stealthy-chi0.3)"
    run "$PY" "$SCRIPTS/t3/confirm.py" --b1c "$b1c" --t3 "$t3" --output "$d/confirm.txt"
    run "$PY" "$SCRIPTS/t3/secondary_traps.py" --b1c "$b1c" --t3 "$t3" --array-stats "$HG_BIN/array_stats" --output "$d/secondary.txt"
    run "$PY" "$SCRIPTS/t3/tables.py" --b1c "$b1c" --t3 "$t3" --output "$d/delta.dat"
}
