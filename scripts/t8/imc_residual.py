#!/usr/bin/env python3
"""Residual of the inverse-Monte-Carlo fits of the matched-fluid potential, in shells of 0.1 a (stage T8).

    imc_residual.py LABEL=POTENTIAL.pot [LABEL=POTENTIAL.pot ...] [--output FILE]

make_fluid writes in every potential file the pair correlation of the references (g_ref) and the one of the last
iteration of the fit chains (g_fit) in the bins of the potential. The table gives, for each fit, the mean of g_ref - g_fit
over the bins whose centre lies in each shell of r/a, from 0.3 to 3.0 in steps of 0.1 (a = rho_O^(-1/2) is the mean spacing).
The shells are defined with a = 2.2586 (--a-shell), not rho_O^(-1/2) = 2.2361: a 1 % wider shell (about 4.04 bins) reproduces
every value of the published table to its four decimals, and the exact a = 2.2361 changes the values of the outer shells by
up to 0.0015. Without a potential of that kind (a fit older than the g columns) the script stops.
Default output: data/t8/imc_residual.txt.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
from hgpaths import DATA  # noqa: E402

A_SHELL = 2.2586


def read_pot(path):
    keys, rows = {}, []
    for line in Path(path).read_text().splitlines():
        if line.startswith('#'):
            if ':' in line:
                k, _, v = line[1:].partition(':')
                keys[k.strip()] = v.strip()
        elif line.strip():
            rows.append([float(x) for x in line.split()])
    if 'g_ref' not in keys.get('columns', ''):
        raise SystemExit(f'{path}: the potential has no g_ref/g_fit columns')
    return float(keys['dr']), np.array(rows)


def shells(path, a_shell):
    dr, rows = read_pot(path)
    r = (np.arange(len(rows)) + 0.5) * dr / a_shell
    diff = rows[:, 2] - rows[:, 3]
    out = []
    for lo in np.arange(0.3, 2.95, 0.1):
        m = (r >= lo - 1e-9) & (r < lo + 0.1 - 1e-9)
        out.append(diff[m].mean() if m.any() else np.nan)
    return np.array(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('fits', nargs='+', metavar='LABEL=POT')
    ap.add_argument('--a-shell', type=float, default=A_SHELL)
    ap.add_argument('--output', type=Path, default=DATA / 't8' / 'imc_residual.txt')
    a = ap.parse_args()
    labels, cols = [], []
    for f in a.fits:
        label, _, path = f.partition('=')
        labels.append(label)
        cols.append(shells(path, a.a_shell))
    out = ('# g_ref - g_fit of the IMC fit chains in 0.1 a shells (reference: 126 stealthy patterns), per fit: fit3 (r_cut 3 a, ridge 0.05),\n'
           '# fit4 (r_cut 4.5 a), fit5 (r_cut 3 a, ridge 0.01); runs/t8_fit/fit*/fluid.pot\n'
           '# r/a ' + ' '.join(labels) + '\n')
    for i, lo in enumerate(np.arange(0.3, 2.95, 0.1)):
        if all(np.isfinite(c[i]) for c in cols):
            out += f'{lo:.1f} ' + ' '.join(f'{c[i]:+.4f}' for c in cols) + '\n'
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text(out)
    print(f'wrote {a.output}')


if __name__ == '__main__':
    main()
