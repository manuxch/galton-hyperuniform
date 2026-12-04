STAGE_DESC="T1: order map across nine families of arrangements at two densities (Sec. II.B, Tables I-II, Figs. 1-2, Supplement S6)"
STAGE_SWEEPS=(t1)
STAGE_ARRAYS=1
STAGE_NEEDS="pilot (arrangements and sweep: three families reuse its files)"

stage_arrays() {
    need_hyper2d
    local rho
    for rho in 0.2 0.1; do
        run "$PY" "$SCRIPTS/t1/make_arrays.py" --rho "$rho" --out "$ARR/t1" --reuse "$ARR/pilot/rho$rho" --hyper2d "$HYPER2D" -j "$JOBS"
    done
}

stage_analyse() {
    local d=$HG_DATA/t1 rho
    for rho in 0.2 0.1; do run cp "$ARR/t1/rho$rho/structure.txt" "$d/structure_rho$rho.txt"; done
    local coll=("$(res t1)/collect" "$(res pilot)/collect")
    run "$PY" "$SCRIPTS/t1/collapse.py" --structure "$d/structure_rho0.2.txt" "$d/structure_rho0.1.txt" --collect "${coll[@]}" \
        --output "$d/collapse.txt"
    run "$PY" "$SCRIPTS/t1/explore.py" --structure "$d/structure_rho0.2.txt" "$d/structure_rho0.1.txt" --collect "${coll[@]}" --out "$d"
}
