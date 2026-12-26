STAGE_DESC="HP level 2: the effective arrangement left by the trapped grains (persistent homology of the free gaps); block of the T5 arrangements, read by hp3 and dense_flow"
STAGE_ARRAYS=0
STAGE_NEEDS="local, b1, b1c, t3, t4, t5 (arrangements and runs); the Python module gudhi for level2.py"

stage_analyse() {
    local d=$HG_DATA/hp2
    if have_gudhi; then
        run "$PY" "$SCRIPTS/hp2/level2.py" --output "$d/level2.txt" --jobs "$JOBS" --obstacles "$ARR" \
            --runs "$(res b1_dense)/runs" "$(res b1c)/runs" "$(res t3)/runs" "$(res t4)/runs" "$(res t5)/runs"
    else
        echo "note: the Python module gudhi (not packaged in Debian) is not installed: level2.txt is not recomputed;"
        echo "      the expected data/hp2/level2.txt is used as input of the tests below"
        run cp "$REF_DATA/hp2/level2.txt" "$d/level2.txt"
    fi
    run "$PY" "$SCRIPTS/hp2/analyze.py" --level2 "$d/level2.txt" --output "$d/tests.txt"
}

# tables of the stage that this run did not regenerate (listed by the compare step as SKIP)
stage_skip() { have_gudhi || echo level2.txt; }
