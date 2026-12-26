STAGE_DESC="matched-fluid control: 8 stealthy patterns, the fitted potential and 12 matched fluids (Fig. 1g,h; Fig. S3; SI S4)"
STAGE_ARRAYS=1
STAGE_NEEDS=""

# FIT=1 refits the potential (scripts/fit_fluid.sh, 70 min on 12 threads) instead of using data/fluid_control/*.pot.
stage_arrays() {
    need_hyper2d
    run "$SCRIPTS/fluid_control/make_arrays.sh" "$ARR/fluid_control"
}

stage_analyse() {
    run "$PY" "$SCRIPTS/fluid_control/tables.py" "$ARR/fluid_control/stealthy" "$ARR/fluid_control/fluid" \
        --output-dir "$HG_DATA/fluid_control"
}
