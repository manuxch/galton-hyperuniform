#!/usr/bin/env python3
"""Table of stage S1: how the grains leave, by size and class.

    tables.py --runs RUNS_DIR [RUNS_DIR ...] --arrays ARRAYS_DIR [--output FILE]

Writes data/s1/exit_hist.dat: for every (class, grain size), the histogram of the lateral displacement dx of the grains that leave
(physical units, both halves of the split, 1-unit bins from -90 to 90), so that the figures can be drawn without the runs.
RUNS_DIR: run directories of scripts/sweeps/s1.toml; ARRAYS_DIR: the rescaled arrangements (default: runs/arrays/s1).
"""
import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
sys.path.insert(0, str(ROOT / 'scripts' / 's1'))
from hgpaths import DATA, RUNS  # noqa: E402
import sieve  # noqa: E402

EDGES = np.arange(-90.0, 90.0001, 1.0)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--runs', nargs='+', required=True)
    ap.add_argument('--arrays', default=str(RUNS / 'arrays' / 's1'))
    ap.add_argument('--output', type=Path, default=DATA / 's1' / 'exit_hist.dat')
    a = ap.parse_args()
    rs = sieve.load(argparse.Namespace(runs=a.runs, arrays=a.arrays))
    cells = {}
    for r in rs:
        cells.setdefault((r['kind'], r['size']), []).append(r['dx'])
    a.output.parent.mkdir(parents=True, exist_ok=True)
    with open(a.output, 'w') as f:
        f.write('# S1: histogram of dx (physical units) of the grains that leave, per class and grain size; bins of 1 from -90 to 90\n'
                '# (scripts/s1/sieve.py loader, both halves); columns: class size n_exited n_in_range counts[180]\n')
        for (k, s), v in sorted(cells.items()):
            x = np.concatenate(v)
            h = np.histogram(x, EDGES)[0]
            f.write(f'{k} {s:g} {len(x)} {int(h.sum())} ' + ' '.join(str(int(c)) for c in h) + '\n')
    print(f'wrote {a.output}')


if __name__ == '__main__':
    main()
