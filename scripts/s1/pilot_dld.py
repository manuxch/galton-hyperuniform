#!/usr/bin/env python3
"""Table of the exploratory DLD pilot of stage S1.

    pilot_dld.py --runs DIR [--output FILE]

DIR holds the run directories written by pilot_dld.sh, named dld_eps<e>_d<size>/, each with a
trajectories.dat of 200 grains. For every shift epsilon (rows) and grain size d' (columns) the table
gives the mean of dx in physical units (the dx of a rescaled run times d') and, in brackets, its
standard deviation over the grains that leave; "-" where that run was not made. All the grains must
leave (T = 1); the script stops otherwise. Default output: data/s1/pilot_dld.txt.
"""
import argparse
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
from hg_trajectories import read_trajectories  # noqa: E402
from hgpaths import DATA  # noqa: E402

HEADER = ('# S1 exploratory pilot (12/11/2026), not part of the confirmation: one sheared square lattice per epsilon, 200 grains, seed 7,\n'
          '# rho_O = 0.2, R = 0.2, 143 x 34 columns x rows. Mean dx (physical units) [sd], all grains leave (T = 1).\n')


def read(runs):
    cells = {}
    for tf in sorted(Path(runs).glob('dld_eps*_d*/trajectories.dat')):
        m = re.fullmatch(r'dld_eps([\d.]+)_d([\d.]+)', tf.parent.name)
        eps, d = m[1], float(m[2])
        head, cols = read_trajectories(tf)
        if cols['trapped'].any():
            raise SystemExit(f'{tf}: grains trapped; the pilot table assumes T = 1')
        dx = cols['dx'] * d
        n = len(dx)
        mean = dx.mean()
        sd = (((dx - mean) ** 2).sum() / (n - 1)) ** 0.5
        cells[(eps, d)] = (mean, sd)
    return cells


def table(cells):
    eps = sorted({e for e, _ in cells}, key=float)
    sizes = sorted({d for _, d in cells})
    out = HEADER + 'eps   ' + ''.join(f'{d:<11.1f}' for d in sizes).rstrip() + '\n'
    for e in eps:
        row = f'{e:<6}'
        for d in sizes:
            c = cells.get((e, d))
            row += (f'{c[0]:+.1f}[{c[1]:2.0f}]' if c else '-').ljust(11)
        out += row.rstrip() + '\n'
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--runs', required=True)
    ap.add_argument('--output', type=Path, default=DATA / 's1' / 'pilot_dld.txt')
    a = ap.parse_args()
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text(table(read(a.runs)))
    print(f'wrote {a.output}')


if __name__ == '__main__':
    main()
