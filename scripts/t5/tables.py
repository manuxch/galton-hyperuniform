#!/usr/bin/env python3
"""Table of stage T5: response of the flow to block (passages that a trapped grain closes, per trap).

    tables.py [--b1c DIR] [--t5 DIR] [--structure FILE] [--output FILE]

Writes data/t5/response.dat: per class (stealthy, blo, fluid, bhi), the block of the class (mean of data/t5/structure.txt),
T_inf at Phi = 0.03 and the pile share at Phi = 0.01, with t 95 % intervals over the arrangements. DIR: run directories of the sweeps
b1c and t5 (default: runs/b1c_results/b1c/runs and runs/t5_results/t5/runs).
"""
import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
sys.path.insert(0, str(ROOT / 'scripts' / 'b1'))
from hgpaths import DATA, RUNS  # noqa: E402
import flow  # noqa: E402

CLASSES = ('stealthy', 'blo', 'fluid', 'bhi')


def class_means(path, column):
    """Mean of a column of a structure table ('mean[sd]' cells), per class."""
    out = {}
    for line in open(path):
        f = line.split()
        if f and not line.startswith('#') and len(f) > column and '[' in f[column]:
            out[f[0]] = float(f[column].split('[')[0])
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--b1c', type=Path, default=RUNS / 'b1c_results' / 'b1c' / 'runs')
    ap.add_argument('--t5', type=Path, default=RUNS / 't5_results' / 't5' / 'runs')
    ap.add_argument('--structure', type=Path, default=DATA / 't5' / 'structure.txt')
    ap.add_argument('--output', type=Path, default=DATA / 't5' / 'response.dat')
    a = ap.parse_args()
    block = class_means(a.structure, 2)
    runs = [r for r in flow.load([a.b1c, a.t5], True) if r['d'] == 1.2]
    lines = ['# T5 response of the flow to block: class block T_inf(Phi 0.03) lo hi pile(Phi 0.01) lo hi (t 95 % over the arrangements)']
    for c in CLASSES:
        t = flow.t_interval([r['T_inf'] for r in runs if r['cls'] == c and r['rate'] == 0.03])
        p = flow.t_interval([r['pile'] for r in runs if r['cls'] == c and r['rate'] == 0.01])
        lines.append(f'{c} {block[c]:.4f} ' + ' '.join(f'{x:.4f}' for x in (*t, *p)))
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text('\n'.join(lines) + '\n')
    print(f'wrote {a.output}')


if __name__ == '__main__':
    main()
