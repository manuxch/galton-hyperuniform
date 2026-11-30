#!/usr/bin/env python3
"""Table of stage T6: response of the flow to the triplets (tri_share, the share of V traps whose holder is joined to a third obstacle).

    tables.py [--b1c DIR] [--t5 DIR] [--t6 DIR] [--structure FILE] [--output FILE]

Writes data/t6/response.dat: per class (stealthy, tlo, blo, thi, fluid, bhi), the block and tri_share of the class (means of
data/t6/structure.txt), the pile share at Phi = 0.01 and T_inf at Phi = 0.03, with t 95 % intervals over the arrangements. DIR: run
directories of the sweeps b1c, t5 and t6 (default: runs/<stage>_results/<stage>/runs).
"""
import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
sys.path.insert(0, str(ROOT / 'scripts' / 'b1'))
from hgpaths import DATA, RUNS  # noqa: E402
import flow  # noqa: E402

from t5.tables import class_means  # noqa: E402

CLASSES = ('stealthy', 'tlo', 'blo', 'thi', 'fluid', 'bhi')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--b1c', type=Path, default=RUNS / 'b1c_results' / 'b1c' / 'runs')
    ap.add_argument('--t5', type=Path, default=RUNS / 't5_results' / 't5' / 'runs')
    ap.add_argument('--t6', type=Path, default=RUNS / 't6_results' / 't6' / 'runs')
    ap.add_argument('--structure', type=Path, default=DATA / 't6' / 'structure.txt')
    ap.add_argument('--output', type=Path, default=DATA / 't6' / 'response.dat')
    a = ap.parse_args()
    block, tri = class_means(a.structure, 2), class_means(a.structure, 8)
    runs = [r for r in flow.load([a.b1c, a.t5, a.t6], True) if r['d'] == 1.2]
    lines = ['# T6 response of the flow to the triplets: class block tri_share pile(Phi 0.01) lo hi T_inf(Phi 0.03) lo hi (t 95 % over the arrangements)']
    for c in CLASSES:
        p = flow.t_interval([r['pile'] for r in runs if r['cls'] == c and r['rate'] == 0.01])
        t = flow.t_interval([r['T_inf'] for r in runs if r['cls'] == c and r['rate'] == 0.03])
        lines.append(f'{c} {block[c]:.4f} {tri[c]:.4f} ' + ' '.join(f'{x:.4f}' for x in (*p, *t)))
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text('\n'.join(lines) + '\n')
    print(f'wrote {a.output}')


if __name__ == '__main__':
    main()
