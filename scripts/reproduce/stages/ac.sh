STAGE_DESC="ac: correlation between successive lateral steps of single grains, five types of array at two densities (Fig. 4a,b; SI S9)"
STAGE_SWEEPS=(ac)
STAGE_ARRAYS=0
STAGE_NEEDS="t1 (arrangements)"

stage_analyse() {
    run "$PY" "$SCRIPTS/ac/analyze.py" --runs "$(res ac)/runs" --arrays "$ARR" --output "$HG_DATA/ac/correlations.txt" -j "$JOBS"
}
