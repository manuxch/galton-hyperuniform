#!/usr/bin/env python3
"""Table of stage T7: pile share per arrangement at Phi = 0.01 and 0.03 for the stealthy, tlo and the fluid, the 48 new arrangements
(T7) next to the 16 earlier ones (B1C and T6).

    tables.py [--t7 DIR] [--b1c DIR] [--t6 DIR] [--output FILE]

Writes data/t7/piles.dat. DIR: run directories of the sweeps t7, b1c and t6 (default: runs/<stage>_results/<stage>/runs).
"""
import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
sys.path.insert(0, str(ROOT / 'scripts' / 'b1'))
from hgpaths import DATA, RUNS  # noqa: E402
import flow  # noqa: E402

CLASSES = ('stealthy', 'tlo', 'fluid')
RATES = (0.01, 0.03)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--t7', type=Path, default=RUNS / 't7_results' / 't7' / 'runs')
    ap.add_argument('--b1c', type=Path, default=RUNS / 'b1c_results' / 'b1c' / 'runs')
    ap.add_argument('--t6', type=Path, default=RUNS / 't6_results' / 't6' / 'runs')
    ap.add_argument('--output', type=Path, default=DATA / 't7' / 'piles.dat')
    a = ap.parse_args()
    lines = ['# T7 pile share and T_inf per arrangement: set (new = T7 arr030-077, old = B1C and T6) class arrangement feed_rate pile T_inf']
    for tag, dirs in (('new', [a.t7]), ('old', [a.b1c, a.t6])):
        runs = [r for r in flow.load(dirs, True) if r['d'] == 1.2 and r['cls'] in CLASSES and r['rate'] in RATES]
        for r in sorted(runs, key=lambda r: (CLASSES.index(r['cls']), r['rate'], r['idx'])):
            lines.append(f'{tag} {r["cls"]} {r["idx"]:03d} {r["rate"]:g} {r["pile"]:.5f} {r["T_inf"]:.5f}')
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text('\n'.join(lines) + '\n')
    print(f'wrote {a.output}')


if __name__ == '__main__':
    main()
