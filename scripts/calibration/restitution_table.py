#!/usr/bin/env python3
"""Effective grain-obstacle restitution of the engine: beam-averaged excess over the nominal value.

    restitution_table.py [--params examples/params.in] [--output FILE]

Runs `hyperGalton2D --calibrate` (a grain launched without gravity against a fixed obstacle with the solver settings of the
parameter file; the restitution is averaged over 40 impact parameters uniform in [0, 1)) for the nominal coefficients
e = 0.3, 0.5, 0.7, 0.9 and the two settings of the engine's length unit: length_units_per_meter = 1 (the engine's default
scale) and 0.1 (the production value). For each pair it reports, over the impact speeds 0.1, 0.3, 1, 3, 10, the smallest and
largest relative excess of the beam-averaged restitution, and, at the impact speed 0.03, the value below which the restitution
threshold (0.01 in production) lowers it. The text of the paper quotes these numbers: 2.8-5.6 % above nominal with the default
scale, 0.2-0.5 % with 0.1, and a 1 % reduction at speed 0.03. Default output: data/calibration/effective_restitution.txt.
Needs the executable of the build (bin/hyperGalton2D). About 1 s per run.
"""
import argparse
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
from hgpaths import BIN, DATA  # noqa: E402

E_VALUES = [0.3, 0.5, 0.7, 0.9]
SCALES = [1, 0.1]
SPEEDS = [0.1, 0.3, 1, 3, 10]


def beam(params_text, binary, e, scale, base):
    lines = []
    for line in params_text.splitlines():
        key = line.split(':', 1)[0].strip()
        if key == 'obstacle_file':
            line = f'obstacle_file: {(base / line.split(":", 1)[1].strip()).resolve()}'
        elif key == 'restitution_obstacle':
            line = f'restitution_obstacle: {e}'
        elif key == 'length_units_per_meter':
            line = f'length_units_per_meter: {scale}'
        lines.append(line)
    with tempfile.TemporaryDirectory() as t:
        p = Path(t) / 'p.in'
        p.write_text('\n'.join(lines) + '\n')
        out = subprocess.run([str(binary), '--calibrate', str(p)], capture_output=True, text=True, check=True).stdout
    res, inside = {}, False
    for line in out.splitlines():
        if line.startswith('# Beam average'):
            inside = True
        elif inside and line.strip() and not line.startswith('#'):
            f = line.split()
            res[float(f[0])] = float(f[2])
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--params', default=str(ROOT / 'examples' / 'params.in'))
    ap.add_argument('--binary', default=str(BIN / 'hyperGalton2D'))
    ap.add_argument('--output', type=Path, default=DATA / 'calibration' / 'effective_restitution.txt')
    a = ap.parse_args()
    text = Path(a.params).read_text()
    rows = ['# Beam-averaged effective restitution of the engine against the nominal one (hyperGalton2D --calibrate, 40 impact parameters),',
            '# relative excess in per cent, obstacle R of examples/example_obstacles.obs; speeds 0.1 to 10 in units of sqrt(g d)',
            '# columns: length_units_per_meter e_nominal min_excess_pct max_excess_pct(speeds 0.1-10) excess_pct(speed 0.03)']
    for scale in SCALES:
        for e in E_VALUES:
            r = beam(text, a.binary, e, scale, Path(a.params).parent)
            ex = [100 * r[s] for s in SPEEDS]
            rows.append(f'{scale:g} {e:g} {min(ex):+.2f} {max(ex):+.2f} {100 * r[0.03]:+.2f}')
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text('\n'.join(rows) + '\n')
    print('\n'.join(rows))


if __name__ == '__main__':
    main()
