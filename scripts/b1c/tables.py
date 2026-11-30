#!/usr/bin/env python3
"""Table of stage B1C: the stealthy against its matched fluid at d' = 1.2, exploratory (B1) against confirmatory (B1C).

    tables.py [--b1 DIR] [--b1c DIR] [--output FILE]

Writes data/b1c/delta.dat: per stage and feed rate, the difference stealthy - fluid of T_inf and of the share of trapped grains in
piles, with the Welch 95 % interval over the arrangements (B1: arr000-arr011; B1C: 16 new ones). DIR: the run directories of the
sweeps b1_dense and b1c (default: runs/b1_results/b1_dense/runs and runs/b1c_results/b1c/runs).
"""
import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
sys.path.insert(0, str(ROOT / 'scripts' / 'b1'))
from hgpaths import DATA, RUNS  # noqa: E402
import flow  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--b1', type=Path, default=RUNS / 'b1_results' / 'b1_dense' / 'runs')
    ap.add_argument('--b1c', type=Path, default=RUNS / 'b1c_results' / 'b1c' / 'runs')
    ap.add_argument('--output', type=Path, default=DATA / 'b1c' / 'delta.dat')
    a = ap.parse_args()
    lines = ['# B1 (exploratory) and B1C (confirmatory), d\' = 1.2: stealthy - fluid, Welch 95 % interval',
             '# columns: stage Phi dT_inf lo hi dpile lo hi']
    for stage, d in (('B1', a.b1), ('B1C', a.b1c)):
        runs = [r for r in flow.load([d], True) if r['d'] == 1.2 and r['cls'] in ('stealthy', 'fluid')]
        for rate in (0.01, 0.03, 0.1):
            g = {c: [r for r in runs if r['cls'] == c and r['rate'] == rate] for c in ('stealthy', 'fluid')}
            t = flow.welch_interval([r['T_inf'] for r in g['stealthy']], [r['T_inf'] for r in g['fluid']])
            p = flow.welch_interval([r['pile'] for r in g['stealthy']], [r['pile'] for r in g['fluid']])
            lines.append(f'{stage} {rate:g} ' + ' '.join(f'{v:+.4f}' for v in (*t, *p)))
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text('\n'.join(lines) + '\n')
    print(f'wrote {a.output}')


if __name__ == '__main__':
    main()
