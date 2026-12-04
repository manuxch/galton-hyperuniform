STAGE_DESC="T6: matched fluid with the block of the stealthy and the obstacle triplets of trap holders moved down and up (Sec. IV.C, Table IV, Fig. 6)"
STAGE_SWEEPS=(t6)
STAGE_ARRAYS=1
STAGE_NEEDS="t1 (arrangements), b1c and t5 (runs)"

# 32 separate_traps runs of 3000 sweeps, ~14.6 core-hours; also writes scripts/sweeps/t6.toml (identical to the tracked one).
stage_arrays() {
    run "$PY" "$SCRIPTS/t6/make_arrays.py" --out "$ARR/t6" --t1 "$ARR/t1/rho0.2" --jobs "$JOBS"
}

# Calibration of the triplet term (32 runs of 13.5 core-minutes, ~7 core-hours); the constants are those of make_arrays.py.
stage_calib() {
    run "$SCRIPTS/t6/calibration.sh" "$WORK/t6_calib"
}

stage_analyse() {
    local d=$HG_DATA/t6 b1c t5 t6
    b1c=$(res b1c)/runs
    t5=$(res t5)/runs
    t6=$(res t6)/runs
    run "$PY" "$SCRIPTS/t6/structure.py" --output "$d/structure.txt" --jobs "$JOBS" \
        --class stealthy "$(t1_all stealthy-chi0.3)" --class tlo "$ARR/t6/tlo/*.obs" --class blo "$ARR/t5/blo/*.obs" \
        --class thi "$ARR/t6/thi/*.obs" --class fluid "$(t1_all fluid)" --class bhi "$ARR/t5/bhi/*.obs"
    run "$PY" "$SCRIPTS/t6/confirm.py" --b1c "$b1c" --t5 "$t5" --t6 "$t6" --output "$d/confirm.txt"
    run "$PY" "$SCRIPTS/t6/tables.py" --b1c "$b1c" --t5 "$t5" --t6 "$t6" --structure "$d/structure.txt" --output "$d/response.dat"
}
