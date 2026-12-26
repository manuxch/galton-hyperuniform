STAGE_DESC="crossing_field: density of the trajectories of the dense plume and its maxima, stealthy against matched fluid (SI S15)"
STAGE_SWEEPS=(ex_hpt ex_tri_hpt)
STAGE_ARRAYS=0
STAGE_NEEDS="t1 and b1 (arrangements); persistence2D"

stage_analyse() {
    need_p2d
    local d=$HG_DATA/crossing_field opt=(--runs "$(res ex_hpt)" --lattice-runs "$(res ex_tri_hpt)" --arrays "$ARR" --p2d "$P2D")
    run "$PY" "$SCRIPTS/crossing_field/analyze.py" "${opt[@]}" --floor --output "$d/noise_floor.txt"
    run "$PY" "$SCRIPTS/crossing_field/analyze.py" "${opt[@]}" --output "$d/tests.txt"
}
