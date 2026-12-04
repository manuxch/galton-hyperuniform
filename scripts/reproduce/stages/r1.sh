STAGE_DESC="R1 and R1b: robustness of the stealthy-fluid comparisons to the contact model (Sec. V, Supplement S8)"
STAGE_SWEEPS=(r1_dilute r1_dense r1b)
STAGE_ARRAYS=0
STAGE_NEEDS="pilot (arrangements and runs), t7 (arrangements and runs)"

# make_sweeps.py rewrites scripts/sweeps/r1_dilute.toml, r1_dense.toml and r1b.toml (identical to the tracked ones).
stage_arrays() {
    run "$PY" "$SCRIPTS/r1/make_sweeps.py"
}

stage_analyse() {
    local d=$HG_DATA/r1
    run rm -rf "$WORK/r1_work" "$WORK/r1_work_means" "$WORK/r1_work_ref" "$WORK/r1_ref"
    run "$PY" "$SCRIPTS/r1/confirm.py" --dilute "$(res r1_dilute)/runs" --pilot "$(res pilot)/runs" --dense "$(res r1_dense)/runs" \
        --t7 "$(res t7)/runs" --r1b "$(res r1b)/runs" --work "$WORK/r1_work" --output "$d/tests.txt"
    runsh "'$PY' '$SCRIPTS/r1/pile_means.py' --dense '$(res r1_dense)/runs' --t7 '$(res t7)/runs' --work '$WORK/r1_work_means' > '$d/pile_means.txt'"
    run "$PY" "$SCRIPTS/r1/reference.py" --t7 "$(res t7)/runs" --work "$WORK/r1_work_ref" --output "$d/reference_dense.txt"
    run env PILOT_RUNS="$(res pilot)/runs" PILOT_ARRAYS="$ARR/pilot/rho0.2" "$SCRIPTS/r1/reference_dilute.sh" "$WORK/r1_ref"
    run cp "$WORK/r1_ref/pilot_capture.txt" "$d/reference_dilute.txt"
}
