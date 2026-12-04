STAGE_DESC="B1C: confirmation, 16 new stealthy and 16 new matched-fluid arrangements in dense flow at d' = 1.2 (Sec. IV.A, Table IV)"
STAGE_SWEEPS=(b1c)
STAGE_ARRAYS=1
STAGE_NEEDS="t1 (arrangements), b1 (runs, for delta.dat)"

# make_arrays.py also writes scripts/sweeps/b1c.toml (identical to the tracked one).
stage_arrays() {
    run "$PY" "$SCRIPTS/b1c/make_arrays.py" --out "$ARR/b1c" --t1 "$ARR/t1/rho0.2"
}

stage_analyse() {
    local d=$HG_DATA/b1c
    run "$PY" "$SCRIPTS/b1c/confirm.py" --runs "$(res b1c)/runs" --output "$d/confirm.txt"
    run "$PY" "$SCRIPTS/b1c/tables.py" --b1 "$(res b1_dense)/runs" --b1c "$(res b1c)/runs" --output "$d/delta.dat"
}
