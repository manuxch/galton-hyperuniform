STAGE_DESC="T5: matched fluid with the number of passages a trapped grain closes (block) moved down and up (Sec. IV.C, Table IV, Fig. 6)"
STAGE_SWEEPS=(t5)
STAGE_ARRAYS=1
STAGE_NEEDS="t1 (arrangements), b1c (runs)"

# 32 separate_traps runs of 3000 sweeps, ~5 core-hours; also writes scripts/sweeps/t5.toml (identical to the tracked one).
stage_arrays() {
    run "$PY" "$SCRIPTS/t5/make_arrays.py" --out "$ARR/t5" --t1 "$ARR/t1/rho0.2" --jobs "$JOBS"
}

# Calibration of the two arms (8 runs of 13.5 core-minutes); the constants it gives are those of make_arrays.py.
stage_calib() {
    run "$SCRIPTS/t5/calibration.sh" "$WORK/t5_calib"
}

stage_analyse() {
    local d=$HG_DATA/t5 b1c t5
    b1c=$(res b1c)/runs
    t5=$(res t5)/runs
    run "$PY" "$SCRIPTS/t5/structure.py" --output "$d/structure.txt" --jobs "$JOBS" \
        --class stealthy "$(t1_all stealthy-chi0.3)" --class blo "$ARR/t5/blo/*.obs" --class fluid "$(t1_all fluid)" \
        --class bhi "$ARR/t5/bhi/*.obs" --class fluid_a "$(t1_a fluid)" --class fluid_b "$(t1_b fluid)"
    run "$PY" "$SCRIPTS/t5/confirm.py" --b1c "$b1c" --t5 "$t5" --output "$d/confirm.txt"
    run "$PY" "$SCRIPTS/t5/tables.py" --b1c "$b1c" --t5 "$t5" --structure "$d/structure.txt" --output "$d/response.dat"
}
