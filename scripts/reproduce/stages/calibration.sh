STAGE_DESC="engine calibration: effective restitution (Supplement S1) and single against double precision (Supplement S2)"
STAGE_ARRAYS=0
STAGE_NEEDS="(none)"

# precision_check.txt needs a second build against a single-precision Box2D: scripts/calibration/precision_check.sh BUILD_DOUBLE BUILD_SINGLE
stage_analyse() {
    run "$PY" "$SCRIPTS/calibration/restitution_table.py" --params "$ROOT/examples/params.in" \
        --output "$HG_DATA/calibration/effective_restitution.txt"
}
