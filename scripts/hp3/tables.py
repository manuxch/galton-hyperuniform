#!/usr/bin/env python3
"""Table of HP level 3: per class, the share of blockable throats and the residual of the pile share at Phi = 0.01 over the reference
model pile ~ block + tri_share fitted on the development set.

    tables.py [--output FILE]

Reads data/hp3/level3.txt and covariates.txt and the runs of B1C, T3-T6 (scripts/hp3/analyze.py; HG_RUNS) and writes
data/hp3/figure.dat (t 95 % intervals over the arrangements).
"""
import argparse
import importlib.util
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
sys.path.insert(0, str(ROOT / 'scripts' / 'b1'))
from hgpaths import DATA  # noqa: E402
import flow  # noqa: E402

ORDER = [('B1C', 'stealthy'), ('T4', 'lr20'), ('T4', 'lr5'), ('T4', 'lr2.5'), ('T6', 'tlo'), ('T5', 'blo'), ('T6', 'thi'), ('B1C', 'fluid'),
         ('T3', 'sep'), ('T5', 'bhi')]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--output', type=Path, default=DATA / 'hp3' / 'figure.dat')
    a = ap.parse_args()
    spec = importlib.util.spec_from_file_location('hp3_analyze', ROOT / 'scripts' / 'hp3' / 'analyze.py')   # same name as hp2/analyze.py
    an = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(an)
    recs = an.assemble(an.hp2.read_table(DATA / 'hp3' / 'level3.txt'), an.covariates(), an.outcomes())
    dev = [r for r in recs if (r['set'], r['cls']) in an.DEV]
    _, res = an.hp2.ols([np.array([r['block'] for r in dev]), np.array([r['tri'] for r in dev])], np.array([r['pile'] for r in dev]))
    for r, e in zip(dev, res):
        r['res'] = e
    lines = ['# HP level 3 figure: set class blockable lo hi residual(pile, M0) lo hi (t 95 % over the arrangements)']
    for st, c in ORDER:
        rs = [r for r in dev if r['set'] == st and r['cls'] == c]
        b = flow.t_interval([r['blockable'] for r in rs])
        e = flow.t_interval([r['res'] for r in rs])
        lines.append(f'{st} {c} ' + ' '.join(f'{x:.5f}' for x in (*b, *e)))
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text('\n'.join(lines) + '\n')
    print(f'wrote {a.output}')


if __name__ == '__main__':
    main()
