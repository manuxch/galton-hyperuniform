#!/usr/bin/env bash
# Single-particle test against Bruno et al. (2003): their Galton board geometry with the
# Box2D contact model of hyperGalton2D. Writes one lattice per geometry and one run directory per
# (geometry, e, mu) under OUT, runs them in parallel and analyses each with galton_stats.
#
#   scripts/g1_bruno2003.sh OUT "e1:mu1 e2:mu2 ..." [n_grains] [jobs]
#
# With COLLISIONS=1 in the environment each run also writes collisions.dat, the per-collision
# record (scripts/g1_collisions.py analyses it). With ENGINE=event the runs use event_galton, the
# event-driven model of their paper, instead of Box2D: each pair is then e_n:e_t and the run
# directory is OUT/<geometry>/ev_en<e_n>_et<e_t>. A Box2D case may carry a third field, e:mu:gamma,
# the plate drag (plate_damping = plate_angular_damping = gamma, the equal rates of a viscous film
# between disk and plates); its directory is then OUT/<geometry>/e<e>_mu<mu>_g<gamma>.
# GEOMETRIES="L5.4_d1.0 ..." restricts the run to those geometries.
#
# Geometry (cm in the paper, reduced units d = 1 here): hexagonal lattice with period L = 2.7 and
# 5.4 cm (distance between neighbouring centres), obstacle radius rc = 0.2 cm, disks d = 0.4, 0.6,
# 0.8, 1.0 and 1.2 cm, so a = L/d and R = rc/d. 45 rows (their deepest board), periodic in x
# (16 columns; their board is 120 cm wide with walls, far from the single-particle spread).
# Release: from rest at the centre of the feeding box (width L + 2rc, above the gap between two
# neighbouring obstacles of the top row), scattered uniformly by +-d/2; the release point (grain centre)
# is half a grain diameter above the top of the band, i.e. 0.5 d + a sqrt(3)/2 above the top row.
# Sampling: the time and displacement at the midpoint between consecutive rows.
set -euo pipefail

if [[ $# -lt 2 ]]; then
    sed -n 2,9p "$0"
    exit 2
fi
OUT=$1
CONTACTS=$2
NGRAINS=${3:-2000}
JOBS=${4:-$(nproc)}
ROOT=$(cd "$(dirname "$0")/.." && pwd)
BIN=${HG_BIN:-$ROOT/bin}
ROWS=45
COLS=16
mkdir -p "$OUT"

COLLISION_SED=''
[[ ${COLLISIONS:-0} == 1 ]] && COLLISION_SED='s#^\# collision_file: .*#collision_file: collisions.dat#'

calc() { awk "BEGIN { printf \"%.10g\", $1 }"; }

cases=()
for L in 2.7 5.4; do
    for dcm in 0.4 0.6 0.8 1.0 1.2; do
        a=$(calc "$L / $dcm")
        R=$(calc "0.2 / $dcm")
        geo="L${L}_d${dcm}"
        [[ -n ${GEOMETRIES:-} && " $GEOMETRIES " != *" $geo "* ]] && continue
        mkdir -p "$OUT/$geo"
        "$BIN/make_lattice" --spacing "$a" --radius "$R" --columns $COLS --rows $ROWS \
            --notes "Bruno et al. 2003, L = $L cm, d = $dcm cm" --output "$OUT/$geo/lattice.obs"
        dy=$(calc "$a * sqrt(3) / 2")
        amean=$(calc "sqrt($a * $dy)")             # rho_O^(-1/2) of the lattice
        entry=$(calc "1.0001 / $amean")            # entry zone of one grain diameter
        x0=$(calc "($COLS / 2 + 0.5) * $a")        # gap between two obstacles of the top row
        depths=$(awk -v dy="$dy" -v n=$ROWS 'BEGIN { for (k = 1; k < n; ++k) printf "%s%.6f", (k > 1 ? " " : ""), (k + 0.5) * dy }')
        tmax=$(calc "int(10 * $ROWS * $dy / sqrt(2 * $a)) + 200")
        for c in $CONTACTS; do
            IFS=: read -r e mu gamma <<< "$c"
            pe=$e pmu=$mu    # contact keys of params.in (unused by event_galton: left at 0.5, 0.3)
            if [[ ${ENGINE:-box2d} == event ]]; then
                dir="$OUT/$geo/ev_en${e}_et${mu}"
                pe=0.5 pmu=0.3
            elif [[ -n $gamma ]]; then
                dir="$OUT/$geo/e${e}_mu${mu}_g${gamma}"
            else
                dir="$OUT/$geo/e${e}_mu${mu}"
            fi
            DAMP_SED=''
            [[ -n $gamma ]] && DAMP_SED="s#^plate_damping: .*#plate_damping: $gamma#; s#^plate_angular_damping: .*#plate_angular_damping: $gamma#"
            mkdir -p "$dir"
            sed -e "s#^obstacle_file: .*#obstacle_file: ../lattice.obs#" \
                -e "s#^n_grains: .*#n_grains: $NGRAINS#" \
                -e "s#^max_time: .*#max_time: $tmax#" \
                -e "s#^entry_zone: .*#entry_zone: $entry#" \
                -e "s#^\# injection_x: .*#injection_x: $x0#" \
                -e "s#^\# injection_spread: .*#injection_spread: 0.5#" \
                -e "s#^sample_depths: .*#sample_depths: $depths#" \
                -e "s#^restitution_obstacle: .*#restitution_obstacle: $pe#" \
                -e "s#^friction_obstacle: .*#friction_obstacle: $pmu#" \
                -e "s#^output_dir: .*#output_dir: .#" \
                -e "$COLLISION_SED" \
                -e "$DAMP_SED" \
                "$ROOT/examples/params.in" > "$dir/params.in"
            "$BIN/hyperGalton2D" --check "$dir/params.in" > /dev/null
            if [[ ${ENGINE:-box2d} == event ]]; then
                echo "--en $e --et $mu" > "$dir/event.args"
            else
                rm -f "$dir/event.args"
            fi
            cases+=("$dir")
        done
    done
done

run_one() {
    local dir=$1 bin=$2
    local engine=("$bin/hyperGalton2D")
    # shellcheck disable=SC2207
    [[ -f $dir/event.args ]] && engine=("$bin/event_galton" $(cat "$dir/event.args"))
    (cd "$dir" && "${engine[@]}" params.in > run.out 2>&1 &&
        "$bin/galton_stats" --bootstrap 500 --inner 100 --fit-min-depth "$(awk '/^sample_depths:/ { print $(int(NF / 2) + 1) }' params.in)" \
            --output stats.txt trajectories.dat) || echo "FAILED: $dir" >&2
}
export -f run_one
printf '%s\n' "${cases[@]}" | xargs -P "$JOBS" -I{} bash -c 'run_one "$1" "$2"' _ {} "$BIN"
echo "done: ${#cases[@]} runs in $OUT"
