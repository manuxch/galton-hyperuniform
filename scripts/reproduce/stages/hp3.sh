STAGE_DESC="HP level 3: the free space of the bare arrangement (throat widths, blockable throats); covariates read by dense_flow"
STAGE_ARRAYS=0
STAGE_NEEDS="local, hp2 (block of the T5 arrangements), b1, b1c, t3-t6 (arrangements and runs)"

stage_analyse() {
    local d=$HG_DATA/hp3
    run "$PY" "$SCRIPTS/hp3/level3.py" --output "$d/level3.txt" --jobs "$JOBS"
    run "$PY" "$SCRIPTS/hp3/analyze.py" --level3 "$d/level3.txt" --output "$d/tests.txt"
    run "$PY" "$SCRIPTS/hp3/tables.py" --output "$d/figure.dat"
}
