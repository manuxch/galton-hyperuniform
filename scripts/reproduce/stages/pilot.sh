STAGE_DESC="pilot: 30 stealthy, perturbed-lattice and matched-fluid arrangements at rho_O = 0.2 and 0.1 (part of the nine types of T1; Fig. 2; SI S7)"
STAGE_SWEEPS=(pilot)
STAGE_ARRAYS=1
STAGE_NEEDS="fluid_control (the potentials)"

stage_arrays() {
    need_hyper2d
    local rho
    for rho in 0.2 0.1; do
        mkdir -p "$ARR/stealthy_rho$rho"
        runsh "cd '$ARR/stealthy_rho$rho' && '$HYPER2D' '$SCRIPTS/pilot/stealthy_rho$rho.in'"
        run "$PY" "$SCRIPTS/pilot/make_arrays.py" --rho "$rho" --stealthy "$ARR/stealthy_rho$rho" --out "$ARR/pilot" \
            --potential "$HG_DATA/fluid_control/fluid_rho${rho}_chi0.3.pot" -j "$JOBS"
    done
}
# The pilot runs feed the tables of t1 (collapse), x1 and r1; it has no table of its own.
