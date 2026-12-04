STAGE_DESC="summary table of Fig. 7 (stealthy against matched fluid in every stage), built from the tables of the other stages"
STAGE_ARRAYS=0
STAGE_NEEDS="lx_series, t2, s1, x1, b1c, t4, dense_flow (their tables, regenerated or expected)"

stage_analyse() {
    run "$PY" "$SCRIPTS/tables/make_effects.py" --data "$HG_DATA" --output "$HG_DATA/summary/effects.txt"
}
