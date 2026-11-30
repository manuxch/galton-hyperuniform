#!/usr/bin/env python3
"""Exploratory analysis of T1 (not preregistered, section "Exploratorio").

    explore.py --structure S_RHO0.2 S_RHO0.1 --collect DIR [DIR ...] --out DIR

Writes, in DIR:
  families.dat     per density and family: mean and standard error (resampling of arrangements)
                   of every observable in OBS, with the structure columns of make_arrays.py
  descriptors.txt  per density and primary observable: for each structural descriptor x, the
                   weighted least-squares fit of the eight disordered family means on 1, x, x^2 and
                   its Q = sum (r / s)^2 (5 degrees of freedom) and max |r|: which single descriptor
                   orders the families best. Description only: none of these is a test.
"""
import argparse
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import collapse as c  # noqa: E402

OBS = ['trapped_fraction', 'D_eff', 'v_y_fit', 'l_x', 'beta', 't_exit_mean', 'var_dx@70', 'reached@70']
KEYS = ['w1', 'w0', 'sigma_m', 'q99', 'r_c', 'v_traps', 'passages', 'nn_mean', 'nn_sd', 'S0']


def structure(path):
    rho, rows = None, {}
    for line in open(path):
        if line.startswith('#'):
            m = re.search(r'rho_O = ([0-9.]+)', line)
            if m and rho is None:
                rho = float(m.group(1))
            continue
        f = line.split()
        rows[f[0]] = {k: float(f[2 + 2 * i]) for i, k in enumerate(KEYS)}
    return rho, rows


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--structure', nargs='+', required=True)
    ap.add_argument('--collect', nargs='+', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--bootstrap', type=int, default=2000)
    a = ap.parse_args()
    rng = np.random.default_rng(1)
    tables = {}
    for d in a.collect:
        for f in sorted(Path(d).glob('*.arr')):
            m = re.fullmatch(r'(.+)_rho([0-9.]+)_Lx[0-9.]+', f.stem)
            if m:
                t, _, _ = c.cc.read_table(f)
                tables[(c.ALIAS.get(m.group(1), m.group(1)), float(m.group(2)))] = t
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    fam_lines = ['# T1 family means (mean over arrangements) and standard errors (resampling of arrangements)',
                 '# columns: rho family ' + ' '.join(f'{o} se' for o in OBS) + ' ' + ' '.join(KEYS)]
    desc_lines = ['# exploratory: weighted quadratic fit of the 8 disordered family means on one descriptor;'
                  ' Q (5 dof) and max |r|; smaller Q orders the families better',
                  '# columns: rho observable descriptor Q max_abs_r']
    for path in a.structure:
        rho, st = structure(path)
        means = {}
        for fam in c.FAMILIES:
            t = tables[(fam, rho)]
            row = []
            for o in OBS:
                name, _, where = o.partition('@')
                key = (name, where or '-')
                v, se, n = t[key]
                mean, s = c.family_stats(v, se, n, a.bootstrap, rng)
                means[(fam, o)] = (mean, s)
                row.append(f'{mean:.6g} {s:.3g}')
            fam_lines.append(f'{rho:g} {fam} ' + ' '.join(row) + ' ' + ' '.join(f'{st[fam][k]:.5g}' for k in KEYS))
        for o in ('trapped_fraction', 'D_eff', 'v_y_fit'):
            y = np.array([means[(f, o)][0] for f in c.DISORDERED])
            s = np.array([means[(f, o)][1] for f in c.DISORDERED])
            res = []
            for k in KEYS:
                x = np.array([st[f][k] for f in c.DISORDERED])
                _, r, Q = c.wls(np.column_stack([np.ones(8), x, x ** 2]), y, s)
                res.append((Q, k, float(np.abs(r).max())))
            for Q, k, big in sorted(res):
                desc_lines.append(f'{rho:g} {o} {k} {Q:.4g} {big:.4g}')
    (out / 'families.dat').write_text('\n'.join(fam_lines) + '\n')
    (out / 'descriptors.txt').write_text('\n'.join(desc_lines) + '\n')
    print('\n'.join(desc_lines))


if __name__ == '__main__':
    main()
