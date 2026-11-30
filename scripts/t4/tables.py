#!/usr/bin/env python3
"""Table of stage T4: stealthy, its long-range-noise versions (lr20, lr5, lr2.5) and the matched fluid in the dense flow of B1C, d' = 1.2.

    tables.py [--b1c DIR] [--t4 DIR] [--output FILE]

Writes data/t4/delta.dat: per class and feed rate, T_inf minus that of the fluid (Welch 95 % interval over the arrangements) and the
mean share of trapped grains in piles (t 95 % interval). DIR: run directories of the sweeps b1c and t4 (default:
runs/b1c_results/b1c/runs and runs/t4_results/t4/runs).
"""
import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
sys.path.insert(0, str(ROOT / 'scripts' / 'b1'))
from hgpaths import DATA, RUNS  # noqa: E402
import flow  # noqa: E402

CLASSES = ('stealthy', 'lr20', 'lr5', 'lr2.5', 'fluid')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--b1c', type=Path, default=RUNS / 'b1c_results' / 'b1c' / 'runs')
    ap.add_argument('--t4', type=Path, default=RUNS / 't4_results' / 't4' / 'runs')
    ap.add_argument('--output', type=Path, default=DATA / 't4' / 'delta.dat')
    a = ap.parse_args()
    runs = [r for r in flow.load([a.b1c, a.t4], True) if r['d'] == 1.2]
    lines = ['# T4, d\' = 1.2: per class and Phi, T_inf minus fluid (Welch 95 %) and pile share (t 95 %)',
             '# columns: class Phi dT lo hi pile lo hi']
    for c in CLASSES:
        for rate in (0.01, 0.03, 0.1):
            t = [r['T_inf'] for r in runs if r['cls'] == c and r['rate'] == rate]
            fl = [r['T_inf'] for r in runs if r['cls'] == 'fluid' and r['rate'] == rate]
            d = flow.welch_interval(t, fl) if c != 'fluid' else (0.0, 0.0, 0.0)
            p = flow.t_interval([r['pile'] for r in runs if r['cls'] == c and r['rate'] == rate])
            lines.append(f'{c} {rate:g} ' + ' '.join(f'{x:+.4f}' for x in (*d, *p)))
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text('\n'.join(lines) + '\n')
    print(f'wrote {a.output}')


if __name__ == '__main__':
    main()
