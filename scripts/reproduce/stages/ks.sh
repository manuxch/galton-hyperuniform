STAGE_DESC="ks: whole distributions in the stealthy pattern and its matched fluid: pair correlation, neighbours, trap depth, exits, arrival at traps (SI S6)"
STAGE_ARRAYS=0
STAGE_NEEDS="fluid_control, t1, lx_series (arrangements, trap_shapes), s1 and t2 (runs and tables); persistence2D"

stage_analyse() {
    need_p2d
    local d=$HG_DATA/ks sites=$WORK/lx_trap_shapes depths=$WORK/trap_depths_rho0.2.tsv.gz
    [[ $DRY == 1 || -d $sites ]] || die "run_stage.sh lx_series analyse first: $sites is missing"
    run "$PY" "$SCRIPTS/ks/ks_gr.py" --arrays "$ARR" --outdir "$d"
    run "$PY" "$SCRIPTS/ks/ks_gr_cross.py" --arrays "$ARR" --outdir "$d"
    run "$PY" "$SCRIPTS/ks/ks_nn.py" --arrays "$ARR" --outdir "$d"
    run "$PY" "$SCRIPTS/ks/trap_depths.py" --arrays "$ARR/lx_series" --sites "$sites" --p2d "$P2D" --output "$depths"
    run "$PY" "$SCRIPTS/ks/ks_traps.py" --depths "$depths" --tag lx_rho0.2 --outdir "$d"
    run "$PY" "$SCRIPTS/ks/ks_exit.py" --runs "$(res s1)/runs" --arrays "$ARR/s1" --outdir "$d"
    run "$PY" "$SCRIPTS/ks/ks_arrival.py" --runs "$(res t2_arrival)/runs" --outdir "$d"
    run "$PY" "$SCRIPTS/ks/sensitivity.py" --datadir "$d" --depths "$depths" --runs "$(res s1)/runs" --arrays "$ARR/s1"
    runsh "rm -f '$d'/*_null.npz"          # permutation samples, up to 14 MB each
}
