#!/usr/bin/env python3
"""Table of stage T8: pile share per arrangement at Phi = 0.01 and 0.03 for the stealthy, tlo and tnr (96 arrangements each), with the
number of narrow pairs (free gap in [d', 1.5 d') per obstacle) of each arrangement.

    tables.py [--t7 DIR] [--t8 DIR] [--arrays DIR] [--jobs N] [--output FILE]

Writes data/t8/piles.dat. DIR: run directories of the sweeps t7 and t8 (default: runs/<stage>_results/<stage>/runs); ARRAYS: the
arrangements of T7 and T8 (default: runs/arrays/t8, with one directory per class).
"""
import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
sys.path.insert(0, str(ROOT / 'scripts' / 'b1'))
from hgpaths import DATA, RUNS  # noqa: E402
import flow  # noqa: E402

from concurrent.futures import ProcessPoolExecutor  # noqa: E402

CLASSES = ('stealthy', 'tlo', 'tnr')
RATES = (0.01, 0.03)
NAMES = {'stealthy': 'stealthy-chi0.3', 'tlo': 'fluid-tlo', 'tnr': 'fluid-tnr'}


def narrow(path):
    sys.path.insert(0, str(ROOT / 'scripts' / 'local'))
    import descriptors
    return descriptors.describe(Path(path))['narrow']


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--t7', type=Path, default=RUNS / 't7_results' / 't7' / 'runs')
    ap.add_argument('--t8', type=Path, default=RUNS / 't8_results' / 't8' / 'runs')
    ap.add_argument('--arrays', type=Path, default=RUNS / 'arrays' / 't8')
    ap.add_argument('--jobs', type=int, default=4, help='processes for the structure of the arrangements')
    ap.add_argument('--output', type=Path, default=DATA / 't8' / 'piles.dat')
    a = ap.parse_args()
    old = [r for r in flow.load([a.t7], True) if r['d'] == 1.2 and r['cls'] in ('stealthy', 'tlo') and 30 <= r['idx'] < 78]
    runs = old + [r for r in flow.load([a.t8], True) if r['d'] == 1.2]
    files = {(c, i): str(a.arrays / c / f'{NAMES[c]}_rho0.2_arr{i:03d}.obs') for c in CLASSES for i in range(30, 126)}
    with ProcessPoolExecutor(a.jobs) as ex:
        nar = dict(zip(files, ex.map(narrow, files.values())))
    lines = ['# T8 pile share and T_inf per arrangement (arr030-125; stealthy and tlo 030-077 from T7): class arrangement feed_rate pile '
             'T_inf narrow']
    for r in sorted(runs, key=lambda r: (CLASSES.index(r['cls']), r['rate'], r['idx'])):
        lines.append(f'{r["cls"]} {r["idx"]:03d} {r["rate"]:g} {r["pile"]:.5f} {r["T_inf"]:.5f} {nar[r["cls"], r["idx"]]:.5f}')
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text('\n'.join(lines) + '\n')
    print(f'wrote {a.output}')


if __name__ == '__main__':
    main()
