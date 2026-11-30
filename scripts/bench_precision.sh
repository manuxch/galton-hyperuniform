#!/usr/bin/env bash
# Cost of double-precision positions: runs the same cases with two builds of the simulator, one on
# a double-precision Box2D (production) and one on a single-precision Box2D, and reports wall time,
# steps, grain-steps and maximum RSS of each run.
#
#   scripts/bench_precision.sh BIN_DOUBLE BIN_SINGLE [OUT] [REPS]
#
# BIN_DOUBLE and BIN_SINGLE are directories holding hyperGalton2D and make_lattice (the single one
# is built in another build directory with -DBOX2D_DOUBLE_PRECISION=OFF -DHYPERGALTON_ALLOW_SINGLE=ON
# -DHG_BIN_DIR=<elsewhere>, so that it does not overwrite bin/). OUT defaults to $HG_RUNS/bench_precision
# (runs/bench_precision), REPS to 3. Cases, on a triangular lattice (rho_O = 0.2, R = 0.2, 133 x 37,
# periodic in x), e = 0.5, mu = 0.3, 1000 grains, no frames:
#   live100   n_live = 100
#   live1000  all 1000 grains at once
# Runs alternate between the builds. The single-precision trajectories differ from the double ones
# (the dynamics is chaotic), so the cost is compared per grain-step: the sum over grains of the
# steps each spent in the world. Writes OUT/results.txt (one line per run).
set -euo pipefail
if [[ $# -lt 2 || $1 == -h || $1 == --help ]]; then sed -n 2,17p "$0"; exit 2; fi
export LC_ALL=C  # decimal point in printf

BIN_D=$(cd "$1" && pwd)
BIN_S=$(cd "$2" && pwd)
ROOT=$(cd "$(dirname "$0")/.." && pwd)
OUT=${3:-${HG_RUNS:-$ROOT/runs}/bench_precision}
REPS=${4:-3}
command -v /usr/bin/time > /dev/null || { echo "needs /usr/bin/time" >&2; exit 1; }

A=$(awk 'BEGIN { printf "%.10g", sqrt(2 / (sqrt(3) * 0.2)) }')
rm -rf "$OUT"
mkdir -p "$OUT"
"$BIN_D/make_lattice" --spacing "$A" --radius 0.2 --columns 133 --rows 37 \
    --notes "precision benchmark" --output "$OUT/lattice.obs" > /dev/null

params() {  # $1 = n_live (0: all at once)
    local live=$1
    sed -e "s#^obstacle_file: .*#obstacle_file: ../lattice.obs#" \
        -e "s#^n_grains: .*#n_grains: 1000#" \
        -e "s#^max_time: .*#max_time: 1000#" \
        -e "s#^sample_depths: .*#sample_depths: 10 20 30 40 50 60 70#" \
        -e "s#^restitution_obstacle: .*#restitution_obstacle: 0.5#" \
        -e "s#^friction_obstacle: .*#friction_obstacle: 0.3#" \
        -e "s#^frame_interval: .*#frame_interval: 0#" \
        -e "s#^output_dir: .*#output_dir: .#" \
        "$ROOT/examples/params.in" | { if [ "$live" -gt 0 ]; then sed -e "s#^\# n_live: .*#n_live: $live#"; else cat; fi; }
}

# Sum over grains of the time spent in the world (t_exit, or max_time if trapped), in steps
# (time_step 0.001 from examples/params.in, max_time 1000 as set above).
grain_steps() {
    awk '/^#/ { next } { t = ($8 == 1) ? 1000 : $5; s += t / 0.001 } END { printf "%.0f", s }' "$1"
}

printf "%-9s %-6s %3s %8s %8s %10s %12s %8s %8s\n" case build rep steps t_end grain_steps wall_s ns_gstep rss_MB \
    | tee "$OUT/results.txt"
for c in live100 live1000; do
    live=${c#live}; [ "$live" = 1000 ] && live=0
    for r in $(seq 1 "$REPS"); do
        for b in double single; do
            bin=$BIN_D; [ $b = single ] && bin=$BIN_S
            d="$OUT/$c-$b-$r"
            mkdir -p "$d"
            params "$live" > "$d/params.in"
            (cd "$d" && /usr/bin/time -f "%e %M" -o time.txt "$bin/hyperGalton2D" params.in > run.out 2>&1)
            read -r wall rss < "$d/time.txt"
            done_line=$(grep '^# done' "$d/log.out")
            steps=$(sed -E 's/^# done: ([0-9]+) steps.*/\1/' <<< "$done_line")
            tend=$(sed -E 's/.*t = ([0-9.]+),.*/\1/' <<< "$done_line")
            gs=$(grain_steps "$d/trajectories.dat")
            printf "%-9s %-6s %3d %8d %8s %10d %12s %8.0f %8.1f\n" $c $b "$r" "$steps" "$tend" "$gs" "$wall" \
                "$(awk -v w="$wall" -v g="$gs" 'BEGIN { print 1e9 * w / g }')" "$(awk -v m="$rss" 'BEGIN { print m / 1024 }')" \
                | tee -a "$OUT/results.txt"
        done
    done
done
