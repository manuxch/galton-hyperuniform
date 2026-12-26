STAGE_DESC="B1: dense survey, four grain sizes and four feed rates, and the dilute reference (Figs. 5 and 7; SI S12)"
STAGE_SWEEPS=(b1_dense b1_dilute)
STAGE_ARRAYS=1
STAGE_NEEDS="t1 (arrangements)"

# make_arrays.py also writes scripts/sweeps/b1_dense.toml and b1_dilute.toml (identical to the tracked ones).
stage_arrays() {
    run "$PY" "$SCRIPTS/b1/make_arrays.py" --out "$ARR/b1" --t1 "$ARR/t1/rho0.2"
}

stage_analyse() {
    local d=$HG_DATA/b1 half dense dilute
    dense=$(res b1_dense)/runs
    dilute=$(res b1_dilute)/runs
    for half in dev confirm all; do
        run "$PY" "$SCRIPTS/b1/flow.py" --dense "$dense" --dilute "$dilute" --half "$half" --output "$d/flow_$half.txt"
    done
    run "$PY" "$SCRIPTS/b1/survey.py" --dense "$dense" --dilute "$dilute" --output "$d/survey.tsv"
    run "$PY" "$SCRIPTS/b1/tables.py" --dense "$dense" --output "$d/order.dat"
    run "$PY" "$SCRIPTS/b1/size_dependence.py" --dense "$dense" --output "$d/size_dependence.tsv"
    run "$PY" "$SCRIPTS/b1/trap_topology.py" --t1 "$ARR/t1/rho0.2" --array-stats "$HG_BIN/array_stats" --output "$d/trap_h0.txt"
}
