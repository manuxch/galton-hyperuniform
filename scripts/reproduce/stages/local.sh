STAGE_DESC="local descriptors of the arrangements (block, secondary traps, ...) and what sets the piles (Sec. IV.C; exploratory development and validation on B1)"
STAGE_ARRAYS=0
STAGE_NEEDS="b1, b1c, t3, t4 (arrangements and runs)"

stage_analyse() {
    local d=$HG_DATA/local
    run "$PY" "$SCRIPTS/local/descriptors.py" --jobs "$JOBS" --output "$d/descriptors.txt"
    run "$PY" "$SCRIPTS/local/outcomes.py" --output "$d/outcomes.txt"
    run "$PY" "$SCRIPTS/local/analyze.py" --data "$d" --output "$d/development.txt"
    run "$PY" "$SCRIPTS/local/analyze.py" --data "$d" --validate --output "$d/validation.txt"
}
