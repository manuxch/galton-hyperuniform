STAGE_DESC="T7: does the piling gap between the stealthy and the low-triplet fluid (tlo) exist? 48 new arrangements per class (Sec. IV.C-D, Table IV)"
STAGE_SWEEPS=(t7)
STAGE_ARRAYS=1
STAGE_NEEDS="fluid_control (the potential), pilot (the 30 stealthy references of the fluids), b1c and t6 (runs)"

# 48 stealthy (hyper2D), 48 matched fluids (make_fluid, 20000 sweeps) and 48 tlo (separate_traps): ~13.4 core-hours;
# also writes scripts/sweeps/t7.toml (identical to the tracked one).
stage_arrays() {
    need_hyper2d
    run "$PY" "$SCRIPTS/t7/make_arrays.py" --out "$ARR/t7" --jobs "$JOBS"
}

stage_analyse() {
    local d=$HG_DATA/t7 t7 b1c t6
    t7=$(res t7)/runs
    b1c=$(res b1c)/runs
    t6=$(res t6)/runs
    run "$PY" "$SCRIPTS/t6/structure.py" --output "$d/structure.txt" --jobs "$JOBS" \
        --class stealthy "$ARR/t7/stealthy/*.obs" --class tlo "$ARR/t7/tlo/*.obs" --class fluid "$ARR/t7/fluid/*.obs"
    run "$PY" "$SCRIPTS/t7/confirm.py" --t7 "$t7" --b1c "$b1c" --t6 "$t6" --arrays "$ARR/t7" --output "$d/confirm.txt"
    run "$PY" "$SCRIPTS/t7/tables.py" --t7 "$t7" --b1c "$b1c" --t6 "$t6" --output "$d/piles.dat"
}
