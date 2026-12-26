STAGE_DESC="Lx series: 100 stealthy and 100 matched fluids at Lx/a = 20, 40, 80, 160; variance between arrangements and trap capture (Fig. 3; Fig. S6; SI S8, S11)"
STAGE_SWEEPS=(lx_series)
STAGE_ARRAYS=1
STAGE_NEEDS="fluid_control (the potential)"

stage_arrays() {
    need_hyper2d
    run "$SCRIPTS/lx_series/make_arrays.sh" "$ARR/lx_series"
}

stage_analyse() {
    local c d=$HG_DATA/lx_series q sites=$WORK/lx_trap_shapes
    c=$(res lx_series)/collect
    run "$PY" "$SCRIPTS/lx_series/analyze.py" "$c" --output "$d/gamma.txt"
    run "$PY" "$SCRIPTS/lx_series/traps_vs_structure.py" "$c" "$ARR/lx_series" --table "$d/traps.dat" --output "$d/traps_fit.txt"
    for q in 45.6534 88.904 177.808 358.019; do
        run "$PY" "$SCRIPTS/compare_classes.py" "$c/stealthy_rho0.2_Lx$q.arr" "$c/fluid_rho0.2_Lx$q.arr" \
            --labels stealthy,fluid --bootstrap 10000 --seed 1 --output "$d/compare_Lx$q.txt"
    done
    # rest sites of every arrangement and where the trapped grains stopped (needs the trajectories of the runs)
    run rm -rf "$sites"
    run "$PY" "$SCRIPTS/lx_series/trap_shapes.py" --runs "$(res lx_series)/runs" --arrays "$ARR/lx_series" --out "$sites" \
        --traj-convert "$HG_BIN/traj_convert" --grain 1.0 --tol 0.02 -j "$JOBS"
    run cp "$sites/summary.dat" "$d/trap_sites_summary.dat"
    run "$PY" "$SCRIPTS/lx_series/trap_capture.py" "$sites" --output "$d/trap_capture.txt" --table "$d/trap_descriptors.txt" \
        --by-margin "$d/capture_by_margin.dat"
}
