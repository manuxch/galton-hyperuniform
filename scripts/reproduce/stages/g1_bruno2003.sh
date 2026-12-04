STAGE_DESC="G1: single-particle test against Bruno et al. (2003), 80 runs of 2000 grains per model; collisions and the event-driven model (Supplement S1, Fig. S1)"
STAGE_ARRAYS=0
STAGE_NEEDS="(none); the digitised Fig. 4 of Bruno et al. for the transient tables (not distributed)"

# No sweep file: scripts/g1_bruno2003.sh runs its own cases. ~13 core-hours in all (about 25 min on 16 cores for the main table).
stage_analyse() {
    local d=$HG_DATA/g1_bruno2003 g=$HG_REPRO/g1 n=2000
    local box2d="0.5:0.3 0.3:0.3 0.7:0.3 0.5:0.1 0.5:0.5 0.35:0 0.1:0.3 0.95:0.19"
    local event="0.2:0.7 0.35:0.5 0.35:0.7 0.35:0.9 0.35:1.0 0.5:0.7 0.65:0.7 0.8:0.7"
    # Box2D, 8 contact pairs x 10 geometries; the same pair with the collision record; the event-driven model of the paper
    run "$SCRIPTS/g1_bruno2003.sh" "$g/box2d" "$box2d" "$n" "$JOBS"
    run env COLLISIONS=1 "$SCRIPTS/g1_bruno2003.sh" "$g/collisions" "0.5:0.3" "$n" "$JOBS"
    run env COLLISIONS=1 ENGINE=event "$SCRIPTS/g1_bruno2003.sh" "$g/event" "$event" "$n" "$JOBS"
    runsh "'$PY' '$SCRIPTS/g1_bruno2003_table.py' '$g/box2d' > '$d/g1_box2d_table.dat'"
    runsh "'$PY' '$SCRIPTS/g1_bruno2003_table.py' '$g/event' > '$d/g1_event_table.dat'"
    run "$PY" "$SCRIPTS/g1_collisions.py" "$g/collisions" --data "$d/g1_collisions.dat"
    run "$PY" "$SCRIPTS/g1_collisions.py" "$g/event" --data "$d/g1_event_collisions.dat"
    # The plate-drag tables (g1_damping_*.dat) were made from an irregular set of 44 runs (pairs e:mu:gamma, mostly at L5.4_d1.0):
    #   GEOMETRIES=L5.4_d1.0 scripts/g1_bruno2003.sh DIR "e:mu:gamma ..." 2000
    # with the pairs listed in the first column of data/g1_bruno2003/g1_damping_table.dat; they are not part of the chain.
    if [[ -f ${HG_BRUNO_DATA:-$d}/bruno2003_fig4.dat ]]; then
        run "$PY" "$SCRIPTS/g1_transient.py" "$g/box2d" "$g/event" --data "$d/g1_transient.dat" --curves "$d/g1_transient_curves.dat"
    else
        echo "note: bruno2003_fig4.dat (digitised points of Bruno et al., not distributed) not found: the transient tables are skipped"
    fi
}
