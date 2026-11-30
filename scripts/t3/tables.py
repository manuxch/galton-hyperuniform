#!/usr/bin/env python3
"""Table of stage T3: stealthy, matched fluid and trap-separated fluid (sep) in the dense flow of B1C, d' = 1.2.

    tables.py [--b1c DIR] [--t3 DIR] [--output FILE]

Writes data/t3/delta.dat: per feed rate, T_inf of stealthy and sep minus that of the fluid (Welch 95 % interval over the
arrangements), and the mean share of trapped grains in piles per class (t 95 % interval). DIR: run directories of the sweeps
b1c and t3 (default: runs/b1c_results/b1c/runs and runs/t3_results/t3/runs).
"""
import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
sys.path.insert(0, str(ROOT / 'scripts' / 'b1'))
from hgpaths import DATA, RUNS  # noqa: E402
import flow  # noqa: E402

CLASSES = ('stealthy', 'fluid', 'sep')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--b1c', type=Path, default=RUNS / 'b1c_results' / 'b1c' / 'runs')
    ap.add_argument('--t3', type=Path, default=RUNS / 't3_results' / 't3' / 'runs')
    ap.add_argument('--output', type=Path, default=DATA / 't3' / 'delta.dat')
    a = ap.parse_args()
    runs = [r for r in flow.load([a.b1c, a.t3], True) if r['d'] == 1.2]
    lines = ['# T3, d\' = 1.2: T_inf minus fluid (Welch 95 %) for stealthy and sep; pile share per class (t 95 %)',
             '# columns: Phi dT_st lo hi dT_sep lo hi pile_st lo hi pile_fl lo hi pile_sep lo hi']
    for rate in (0.01, 0.03, 0.1):
        v = {c: [r for r in runs if r['cls'] == c and r['rate'] == rate] for c in CLASSES}
        fl = [r['T_inf'] for r in v['fluid']]
        cells = list(flow.welch_interval([r['T_inf'] for r in v['stealthy']], fl)) + \
            list(flow.welch_interval([r['T_inf'] for r in v['sep']], fl))
        for c in CLASSES:
            cells += list(flow.t_interval([r['pile'] for r in v[c]]))
        lines.append(f'{rate:g} ' + ' '.join(f'{x:+.4f}' for x in cells))
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text('\n'.join(lines) + '\n')
    print(f'wrote {a.output}')


if __name__ == '__main__':
    main()
