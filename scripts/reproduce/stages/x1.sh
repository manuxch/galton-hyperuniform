STAGE_DESC="X1: mixing of two sources by superposition of the dilute propagators of T1 and the pilot (Sec. III.D, Fig. 5e-f)"
STAGE_ARRAYS=0
STAGE_NEEDS="t1 and pilot (runs with trajectories)"

stage_analyse() {
    run "$PY" "$SCRIPTS/x1/mixing.py" --t1 "$(res t1)/runs" --pilot "$(res pilot)/runs" --output "$HG_DATA/x1/mixing.txt"
}
