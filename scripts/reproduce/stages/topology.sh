STAGE_DESC="persistent homology of the Lx-series arrangements: descriptors, class separation, scaling, check against GUDHI (Sec. II.D, Supplement S5)"
STAGE_ARRAYS=0
STAGE_NEEDS="lx_series (arrangements, runs, trap_shapes)"

stage_analyse() {
    local d=$HG_DATA/topology topo=$WORK/topology
    [[ $DRY == 1 || -d $WORK/lx_trap_shapes ]] || die "run_stage.sh lx_series analyse first: $WORK/lx_trap_shapes is missing"
    run rm -rf "$topo"
    run "$PY" "$SCRIPTS/topology/alpha_persistence.py" --arrays "$ARR/lx_series" --out "$topo" --grain 1.0 --margin 3.0 -j "$JOBS"
    run cp "$topo/summary.dat" "$d/persistence_summary.dat"
    run "$PY" "$SCRIPTS/topology/topology_tests.py" --topology "$topo" --collect "$(res lx_series)/collect" \
        --traps "$HG_DATA/lx_series/traps.dat" --sites "$WORK/lx_trap_shapes" --out "$d"
    if have_gudhi; then
        # one arrangement in 60 of the Lx series (the Python module gudhi is not packaged in Debian)
        local sample=$WORK/gudhi_sample
        runsh "rm -rf '$sample' && mkdir -p '$sample' && find '$ARR/lx_series' -name '*.obs' | sort | awk 'NR%60==1' | while read -r f; do ln -s \"\$f\" '$sample'/\$(echo \"\${f#$ARR/lx_series/}\" | tr / _); done"
        run "$PY" "$SCRIPTS/topology/gudhi_crosscheck.py" --arrays "$sample" --output "$d/gudhi_crosscheck.txt"
    else
        echo "note: the Python module gudhi is not installed: the check against GUDHI is skipped (it needs the Python module gudhi, not packaged in Debian)"
    fi
}
