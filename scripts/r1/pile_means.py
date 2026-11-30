#!/usr/bin/env python3
"""Descriptive table of stage R1, added after the one-shot confirmation: mean pile share per
class, contact pair and feed rate, and the relative pile reduction of the stealthy pattern, 1 - pile_stealthy / pile_fluid.

    pile_means.py --dense runs/r1_dense_results/r1_dense/runs --t7 runs/t7_results/t7/runs --work DIR > data/r1/pile_means.txt

It selects and loads the runs exactly as scripts/r1/confirm.py does (its link_runs, idx_of and flow.load; production = the T7 twins
arr030-arr045) and writes no verdict: it is not part of the preregistered tests. DIR must not exist.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts' / 'r1'))
import confirm as c  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--dense', required=True)
    ap.add_argument('--t7', required=True)
    ap.add_argument('--work', required=True)
    a = ap.parse_args()
    work = Path(a.work)
    if work.exists():
        sys.exit(f'{work} exists; give a new directory')
    t7 = Path(a.t7)
    sets = {c.PRODUCTION: c.dense_runs(t7, work, 'production',
                                       lambda n: '_feed_rate' in n and c.idx_of(t7 / n) in c.DENSE_IDX)}
    for p in c.PAIRS:
        sets[p] = c.dense_runs(Path(a.dense), work, f'pair_{c.tag(*p)}', (lambda t: lambda n: f'-d1.2{t}_' in n)(c.tag(*p)))
    print('# R1, descriptive (scripts/r1/pile_means.py, after the confirmation): mean pile share over the 16 arrangements')
    print('# pair Phi | stealthy fluid tlo | n per class | 1 - stealthy/fluid')
    for p, runs in sets.items():
        for rate in (c.F_PILE, c.F_T):
            v = {k: list(c.vals(runs, k, rate, 'pile').values()) for k in c.DENSE_CLASSES}
            m = {k: float(np.mean(x)) for k, x in v.items()}
            label = c.tag(*p) + (' (production)' if p == c.PRODUCTION else '')
            print(f"{label} {rate:g} | {m['stealthy']:.4f} {m['fluid']:.4f} {m['tlo']:.4f} | "
                  f"{' '.join(str(len(v[k])) for k in c.DENSE_CLASSES)} | {1 - m['stealthy'] / m['fluid']:.3f}")


if __name__ == '__main__':
    main()
