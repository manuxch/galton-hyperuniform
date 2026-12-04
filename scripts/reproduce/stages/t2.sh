STAGE_DESC="T2: capture per trap against barrier depth and arrival energy; V traps against persistence bars (Sec. III.C, Fig. 4, Supplement S5)"
STAGE_SWEEPS=(t2_arrival)
STAGE_ARRAYS=0
STAGE_NEEDS="lx_series (arrangements, trap_shapes), t1 (arrangements); persistence2D"

stage_analyse() {
    need_p2d
    local d=$HG_DATA/t2 sites=$WORK/lx_trap_shapes half runs
    [[ $DRY == 1 || -d $sites ]] || die "run_stage.sh lx_series analyse first: $sites is missing"
    for half in dev confirm all; do
        local extra=()
        [[ $half == all ]] && extra=(--by-barrier "$d/by_barrier.txt")
        run "$PY" "$SCRIPTS/t2/barrier_capture.py" --arrays "$ARR/lx_series" --sites "$sites" --p2d "$P2D" --half "$half" \
            --output "$d/barrier_capture_$half.txt" "${extra[@]}"
    done
    runs=$(res t2_arrival)/runs
    for half in dev confirm; do
        run "$PY" "$SCRIPTS/t2/arrival.py" --runs "$runs" --arrays "$ARR/lx_series/Lx80" --sites "$sites" --p2d "$P2D" \
            --half "$half" --output "$d/arrival_$half.txt"
    done
    run "$PY" "$SCRIPTS/t2/arrival.py" --runs "$runs" --arrays "$ARR/lx_series/Lx80" --sites "$sites" --p2d "$P2D" \
        --half all --output "$WORK/arrival_all.txt" --by-arrival "$d/by_arrival.txt"
    run "$PY" "$SCRIPTS/t2/check_trap_count.py" "$ARR/t1/rho0.1" "$ARR/t1/rho0.2" --p2d "$P2D" --array-stats "$HG_BIN/array_stats" \
        --jobs "$JOBS" --output "$d/trap_count.txt"
}
