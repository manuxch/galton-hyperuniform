STAGE_DESC="dense-flow summary: every arrangement run at d' = 1.2 with its block, triplets, pile share and T_inf; class means (Table IV, Fig. 6)"
STAGE_ARRAYS=0
STAGE_NEEDS="b1c, t3-t8 (arrays and runs), hp3 (covariates)"

stage_analyse() {
    run "$PY" "$SCRIPTS/dense_flow/tables.py" --jobs "$JOBS" --arrays "$ARR/t8" --output-dir "$HG_DATA/dense_flow"
}
