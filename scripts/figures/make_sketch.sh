#!/usr/bin/env bash
# Paths for the channel sketch of Fig. 1 (illustration only, not a measurement): 40 non-interacting grains released together from the
# centre of one stealthy chi = 0.3 arrangement (rho_O = 0.2, data/figure1), production contacts, a frame every 0.25 time units.
# Writes data/figure1/sketch_paths.dat (grain x y per frame, and the band limits) and data/figure1/sketch_run.txt (provenance).
#
#   scripts/figures/make_sketch.sh        # about a minute; needs bin/hyperGalton2D (HG_BIN) and examples/params.in
#
# HG_DATA, HG_BIN and HG_RUNS (scripts/hgpaths.py) change where the arrangement is read, the executable is taken and the run is made.
set -euo pipefail
if [[ ${1:-} == -h || ${1:-} == --help ]]; then sed -n 2,8p "$0"; exit 2; fi
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
DATA=${HG_DATA:-$ROOT/data}
BIN=${HG_BIN:-$ROOT/bin}
RUNS=${HG_RUNS:-$ROOT/runs}
OBS=$DATA/figure1/stealthy-chi0.3_rho0.2_arr000.obs
OUT=$RUNS/figure1_sketch
[[ -x $BIN/hyperGalton2D ]] || { echo "$BIN/hyperGalton2D not found: build the simulator first" >&2; exit 1; }
rm -rf "$OUT"; mkdir -p "$OUT"
LX=$(awk '/^# Lx:/ {print $3}' "$OBS")
X0=$(awk -v l="$LX" 'BEGIN {printf "%.6f", l / 2}')
sed -e "s#^obstacle_file: .*#obstacle_file: $OBS#" \
    -e "s#^n_grains: .*#n_grains: 40#" \
    -e "s#^max_time: .*#max_time: 400#" \
    -e "s#^\# injection_x: .*#injection_x: $X0#" \
    -e "s#^\# injection_spread: .*#injection_spread: 0.5#" \
    -e "s#^frame_interval: .*#frame_interval: 250#" \
    -e "s#^output_dir: .*#output_dir: .#" \
    "$ROOT/examples/params.in" > "$OUT/params.in"
(cd "$OUT" && "$BIN/hyperGalton2D" params.in > run.out)
python3 - "$OUT" "$DATA/figure1" "$X0" <<'PY'
import sys
from pathlib import Path
out, data, x0 = Path(sys.argv[1]), Path(sys.argv[2]), float(sys.argv[3])
rows, band = [], None
for k, f in enumerate(sorted((out / 'frames').glob('frm_*.xy'))):
    seen = set()
    for line in open(f):
        if line.startswith('#'):
            continue
        p = line.split()
        if band is None and p[0] == '-2':
            band = [float(p[3])]
        elif len(band or []) == 1 and p[0] == '-3':
            band.append(float(p[3]))
        if int(p[0]) >= 100000 and p[0] not in seen:   # grains (id 100000 + n); the periodic copies are skipped
            seen.add(p[0])
            rows.append(f'{k} {int(p[0]) - 100000} {float(p[2]) - x0:.4f} {float(p[3]):.4f}')
(data / 'sketch_paths.dat').write_text(f'# band_bottom: {band[0]}\n# band_top: {band[1]}\n# x0: {x0}\n# frame grain x-x0 y (y as in the simulation); from make_sketch.sh\n' + '\n'.join(rows) + '\n')
keys = ('program', 'git', 'box2d', 'params_sha256', 'obstacle_sha256_body', 'seed', 'n_grains', 'exited', 'trapped')
hdr = []
for l in open(out / 'trajectories.dat', 'rb'):
    if not l.startswith(b'# '):
        break
    l = l.decode('utf-8', 'replace')
    if l.split(':')[0][2:] in keys:
        hdr.append(l)
(data / 'sketch_run.txt').write_text(''.join(hdr))
print(len(rows), 'points')
PY
