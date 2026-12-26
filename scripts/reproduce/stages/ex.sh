STAGE_DESC="ex: exit distributions of dense flow from a central source, stealthy, matched fluid and triangular lattice (SI S14)"
STAGE_SWEEPS=(ex ex_tri)
STAGE_ARRAYS=0
STAGE_NEEDS="t1 and b1 (arrangements)"

stage_analyse() {
    local d=$HG_DATA/ex s
    for s in ex_stats ex_tests ex_rates ex_audit ex_tri ex_tri_window; do run "$PY" "$SCRIPTS/ex/$s.py" --outdir "$d"; done
    run "$PY" "$SCRIPTS/ex/ex_power.py" --outdir "$d" --procs "$JOBS"
    runsh "rm -f '$d'/*_null.npz"          # permutation samples
}
