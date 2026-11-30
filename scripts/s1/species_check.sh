#!/usr/bin/env bash
# Check of the rescaling of stage S1 against the grain species of the simulator: a grain of diameter d'
# in the original arrangement (species_diameter) against the unit grain in the arrangement divided by d'.
#
#   scripts/s1/species_check.sh [OUT]
#
# OUT defaults to $HG_RUNS/s1_species. Four cases (DLD eps 0.25 with d' 1.2 and 1.7; stealthy chi 0.3 arr029
# with 0.6; triangular lattice with 1.4), each run twice with 1000 grains, seed 7, max_time 2000: 8 runs.
# The stealthy and triangular arrangements are those of the T1 families at rho_O = 0.2
# ($HG_RUNS/arrays/t1/rho0.2, or T1=DIR). The table data/s1/species_vs_rescaled.txt is compiled with
# scripts/s1/species_check.py. Needs the executables of the build (bin/). Runs JOBS (default 4) at a time.
set -euo pipefail
if [[ ${1:-} == -h || ${1:-} == --help ]]; then sed -n 2,11p "$0"; exit 2; fi

root=$(cd "$(dirname "$0")/../.." && pwd)
runs=${HG_RUNS:-$root/runs}
out=${1:-$runs/s1_species}
t1=${T1:-$runs/arrays/t1/rho0.2}
bin=${HG_BIN:-$root/bin}
jobs=${JOBS:-4}
a=2.23606797749979
mkdir -p "$out/arrays" "$out/runs"

dld=$out/arrays/dld_eps0.25.obs
[[ -f $dld ]] || "$bin/make_lattice" --spacing "$a" --radius 0.2 --columns 143 --rows 34 --row-spacing "$a" \
    --row-shift 0.25 --created 2026-11-12 --output "$dld" > /dev/null
stealthy=$t1/stealthy-chi0.3/stealthy-chi0.3_rho0.2_arr029.obs
tri=$t1/lattice/lattice_rho0.2_arr000.obs
[[ -f $stealthy && -f $tri ]] || { echo "T1 arrangements not found in $t1" >&2; exit 1; }

tasks=()
mk() {  # name arrangement [extra key]
    mkdir -p "$out/runs/$1"
    sed -e "s|^obstacle_file:.*|obstacle_file: $2|" -e 's/^n_grains:.*/n_grains: 1000/' -e 's/^seed:.*/seed: 7/' \
        -e "s|^output_dir:.*|output_dir: $out/runs/$1|" "$root/examples/params.in" > "$out/runs/$1/p.in"
    [[ -z ${3:-} ]] || echo "$3" >> "$out/runs/$1/p.in"
    tasks+=("$out/runs/$1")
}
resc() {  # arrangement d' -> path of the rescaled file
    python3 "$root/scripts/s1/rescale_arrays.py" --out "$out/arrays" "$1" --size "$2" > /dev/null
    echo "$out/arrays/d$2/$(basename "${1%.obs}")_d$2.obs"
}
for d in 1.2 1.7; do
    mk "dld025_d${d}_species" "$dld" "species_diameter: $d"
    mk "dld025_d${d}_rescaled" "$(resc "$dld" $d)"
done
mk stealthy_d0.6_species "$stealthy" "species_diameter: 0.6"
mk stealthy_d0.6_rescaled "$(resc "$stealthy" 0.6)"
mk tri_d1.4_species "$tri" "species_diameter: 1.4"
mk tri_d1.4_rescaled "$(resc "$tri" 1.4)"
printf '%s\n' "${tasks[@]}" | xargs -P "$jobs" -I{} bash -c "cd {} && '$bin/hyperGalton2D' p.in > out.txt 2>&1"
python3 "$root/scripts/s1/species_check.py" --runs "$out/runs"
