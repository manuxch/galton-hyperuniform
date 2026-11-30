#!/usr/bin/env python3
"""Table of stage B1: transmission against injection order in the dense monodisperse flow.

    tables.py --dense RUNS_DIR [--output FILE]

Writes data/b1/order.dat: for every (class, size, feed rate), the fraction of grains that leave in consecutive windows of 125 grains
in injection order (mean over the arrangements or seeds), so that the figures can be drawn without the runs. RUNS_DIR: run directories
of the sweep b1_dense (default: runs/b1_results/b1_dense/runs).
"""
import argparse
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
sys.path.insert(0, str(ROOT / 'scripts' / 'b1'))
from hgpaths import DATA, RUNS  # noqa: E402
import flow  # noqa: E402
from hg_trajectories import read_trajectories  # noqa: E402

WINDOW = 125


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--dense', type=Path, default=RUNS / 'b1_results' / 'b1_dense' / 'runs')
    ap.add_argument('--output', type=Path, default=DATA / 'b1' / 'order.dat')
    a = ap.parse_args()
    cells = defaultdict(list)
    for rd in sorted(a.dense.glob('*/')):
        if not (rd / 'trajectories.dat').exists():
            continue
        cls, d, _, rate = flow.describe(flow.read_params(rd / 'params.in'), rd.name)
        _, c = read_trajectories(rd / 'trajectories.dat')
        out = ~c['trapped'][np.argsort(c['id'])]
        n = len(out) // WINDOW
        cells[(cls, d, rate)].append(out[:n * WINDOW].reshape(n, WINDOW).mean(axis=1))
    a.output.parent.mkdir(parents=True, exist_ok=True)
    with open(a.output, 'w') as f:
        f.write(f'# B1: fraction of grains that leave per window of {WINDOW} grains in injection order, mean over the runs of '
                'the cell (both halves)\n# columns: class size feed_rate n_runs T[window 0] T[window 1] ...\n')
        for (cls, d, rate), v in sorted(cells.items()):
            m = min(len(x) for x in v)
            mean = np.mean([x[:m] for x in v], axis=0)
            f.write(f'{cls} {d:g} {rate:g} {len(v)} ' + ' '.join(f'{x:.4f}' for x in mean) + '\n')
    print(f'wrote {a.output}')


if __name__ == '__main__':
    main()
