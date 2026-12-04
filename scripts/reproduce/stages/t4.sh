STAGE_DESC="T4: stealthy arrangements with long-range density noise above L a, three cutoffs (Sec. IV.B, Table IV, Fig. 7)"
STAGE_SWEEPS=(t4)
STAGE_ARRAYS=1
STAGE_NEEDS="t1 (arrangements), b1c (runs)"

# also writes scripts/sweeps/t4.toml (identical to the tracked one).
stage_arrays() {
    run "$PY" "$SCRIPTS/t4/make_arrays.py" --out "$ARR/t4" --t1 "$ARR/t1/rho0.2"
}

stage_analyse() {
    local d=$HG_DATA/t4 b1c t4 c
    b1c=$(res b1c)/runs
    t4=$(res t4)/runs
    run "$PY" "$SCRIPTS/t3/structure.py" --grain 1.2 --output "$d/structure.txt" \
        --class stealthy "$(t1_all stealthy-chi0.3)" --class fluid "$(t1_all fluid)" \
        --class lr20 "$ARR/t4/lr20/*.obs" --class lr5 "$ARR/t4/lr5/*.obs" --class lr2.5 "$ARR/t4/lr2.5/*.obs" \
        --class stealthy_a "$(t1_a stealthy-chi0.3)" --class stealthy_b "$(t1_b stealthy-chi0.3)"
    run "$PY" "$SCRIPTS/t4/confirm.py" --b1c "$b1c" --t4 "$t4" --output "$d/confirm.txt"
    run "$PY" "$SCRIPTS/t4/secondary.py" --array-stats "$HG_BIN/array_stats" --output "$d/secondary.txt"
    run "$PY" "$SCRIPTS/t4/tables.py" --b1c "$b1c" --t4 "$t4" --output "$d/delta.dat"
}
