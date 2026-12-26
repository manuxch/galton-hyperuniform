STAGE_DESC="S1: exit displacement against grain size in sheared-lattice and disordered arrangements (Fig. S7; SI S10)"
STAGE_SWEEPS=(s1)
STAGE_ARRAYS=1
STAGE_NEEDS="t1 (arrangements)"

# make_arrays.py also writes scripts/sweeps/s1.toml (identical to the tracked one).
stage_arrays() {
    run "$PY" "$SCRIPTS/s1/make_arrays.py" --out "$ARR/s1" --t1 "$ARR/t1/rho0.2"
}

stage_analyse() {
    local d=$HG_DATA/s1 runs half
    runs=$(res s1)/runs
    for half in dev confirm; do
        run "$PY" "$SCRIPTS/s1/sieve.py" --runs "$runs" --arrays "$ARR/s1" --half "$half" --output "$d/sieve_$half.txt"
    done
    run "$PY" "$SCRIPTS/s1/overlap.py" --runs "$runs" --arrays "$ARR/s1" --half confirm --output "$d/overlap_confirm.txt"
    run "$PY" "$SCRIPTS/s1/tables.py" --runs "$runs" --arrays "$ARR/s1" --output "$d/exit_hist.dat"
    # two small independent runs: the exploratory DLD pilot (40 runs of 3 s) and the check of the rescaling (8 runs)
    run "$SCRIPTS/s1/pilot_dld.sh" "$HG_RUNS/s1_pilot"
    run env T1="$ARR/t1/rho0.2" "$SCRIPTS/s1/species_check.sh" "$HG_RUNS/s1_species"
}
