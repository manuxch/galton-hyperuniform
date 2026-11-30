#!/usr/bin/env python3
"""Dense production reference of stage R1: the T7 runs of arrangements 30 to 45 at the production contact pair.

    reference.py --t7 runs/t7_results/t7/runs --work DIR [--output FILE]

The preregistered comparison of R1 asks whether a change of the contact pair (e, mu) moves the stealthy-minus-fluid
pile difference by less than a factor 2 from its production value. This writes that production value, from the
runs of scripts/sweeps/t7.toml with arrangement index 30 to 45 and feed rates 0.01 and 0.03, selected and loaded as
confirm.py does: per feed rate and observable (pile share, T_inf), the mean and standard deviation over the 16
arrangements of the stealthy, fluid and low-block-fluid (tlo) classes, the difference stealthy - fluid and its 95 %
Welch interval. The difference of the pile share at 0.01 is REF in confirm.py. DIR (links to the runs) must not exist.
Default output: data/r1/reference_dense.txt.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
sys.path.insert(0, str(ROOT / 'scripts' / 'r1'))
from hgpaths import DATA  # noqa: E402
import confirm as c  # noqa: E402

HEADER = ('# R1 dense reference: production (e, mu) = (0.5, 0.3), T7 runs of arr030-arr045 (runs/t7_results/t7/runs), computed 28/11/2026 before any R1 run\n'
          '# columns: Phi observable mean_stealthy sd_stealthy mean_fluid sd_fluid mean_tlo sd_tlo diff_s-f lo95 hi95 (Welch) n_per_class\n')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--t7', required=True)
    ap.add_argument('--work', required=True)
    ap.add_argument('--output', type=Path, default=DATA / 'r1' / 'reference_dense.txt')
    a = ap.parse_args()
    work, t7 = Path(a.work), Path(a.t7)
    if work.exists():
        sys.exit(f'{work} exists; give a new directory')
    runs = c.dense_runs(t7, work, 'production', lambda n: '_feed_rate' in n and c.idx_of(t7 / n) in c.DENSE_IDX)
    out = HEADER
    for rate in (c.F_PILE, c.F_T):
        for key, name in (('pile', 'pile'), ('T_inf', 'T_inf')):
            v = {k: np.array(list(c.vals(runs, k, rate, key).values())) for k in c.DENSE_CLASSES}
            m, lo, hi = c.diff(runs, rate, key)
            n = len(v['stealthy'])
            out += (f'{rate:g} {name} {v["stealthy"].mean():.4f} {v["stealthy"].std(ddof=1):.4f} {v["fluid"].mean():.4f} '
                    f'{v["fluid"].std(ddof=1):.4f} {v["tlo"].mean():.4f} {v["tlo"].std(ddof=1):.4f} {m:+.4f} {lo:+.4f} {hi:+.4f} {n}\n')
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text(out)
    print(f'wrote {a.output}')


if __name__ == '__main__':
    main()
