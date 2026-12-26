#!/usr/bin/env python3
"""Power of the permutation KS tests to a rescaling of one class (calibration, not a test).

    sensitivity.py --depths FILE.tsv.gz [--datadir data/ks] [--sims5 400] [--sims8 600]

By simulation, on the real data: the arrangements are split at random into two groups (equal sizes; inside each box
width for the Lx series), the values of one group are rescaled by (1 + delta) (depths: a change of scale; dx: a change of
the spread at fixed centre), and the KS distance D between the groups is compared with the 95th percentile of the
permutation null of D (from ks_traps.py / ks_exit.py). Power(delta) is the share of simulations with D above it
(delta = 0 gives the size of the procedure, ~5 % in the table). delta_50 is the rescaling with power 50 %, interpolated
linearly between grid points; the power at a few fixed delta is also printed. The groups are random splits of the pooled
arrangements of both classes, so a real class difference (if any) adds a little to every power.
"""
import argparse
import gzip
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hgpaths import DATA, RUNS  # noqa: E402
sys.path.insert(0, str(HERE.parent / 's1'))
import permks  # noqa: E402
import sieve  # noqa: E402  (loader only)


def split_label(n_arr, strata, rng):
    lab = np.zeros(n_arr, bool)
    for s in np.unique(strata):
        idx = np.nonzero(strata == s)[0]
        lab[rng.permutation(idx)[: len(idx) // 2]] = True
    return lab


def power_curve(values, arr, n_arr, strata, q95, deltas, sims, rng):
    out = []
    for d in deltas:
        hit = 0
        for _ in range(sims):
            lab = split_label(n_arr, strata, rng)
            v = values * np.where(lab[arr], 1.0 + d, 1.0)
            hit += permks.KS(v, arr, n_arr).stat(lab) > q95
        out.append(hit / sims)
    return np.array(out)


def delta50(deltas, power):
    if power.max() < 0.5 or power.min() > 0.5:
        return float('nan')
    return float(np.interp(0.5, power, deltas))   # power increases with delta


def fmt(name, q95, deltas, pw, sims):
    d50 = delta50(np.array(deltas), pw)
    cells = ' '.join(f'{d:g}:{p:.2f}' for d, p in zip(deltas, pw))
    return (f'{name}: null95 of D {q95:.5f}; delta_50 = {d50:.4f} ({100 * d50:.1f} %); power by delta [{sims} simulations, '
            f'Monte Carlo SE <= {0.5 / np.sqrt(sims):.3f}]: {cells}')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--datadir', default=str(DATA / 'ks'))
    ap.add_argument('--depths', required=True, help='trap depths of the Lx series (trap_depths.py)')
    ap.add_argument('--sims5', type=int, default=400)
    ap.add_argument('--sims8', type=int, default=600)
    ap.add_argument('--runs', default=str(RUNS / 's1/runs'))
    ap.add_argument('--arrays', default=str(RUNS / 'arrays/s1'))
    args = ap.parse_args()
    D = Path(args.datadir)
    rng = np.random.default_rng(20261207)
    out = ['# sensitivity.py: power of the permutation KS test to a rescaling delta of one class (simulated on the real data)']
    out += permks.provenance([__file__, permks.__file__])
    grid = [0, 0.008, 0.012, 0.016, 0.020, 0.024, 0.03]
    arr_s, lx, dep = [], [], []
    with gzip.open(args.depths, 'rt') as f:
        for line in f:
            if not line.startswith('#'):
                t = line.split()
                arr_s.append(t[0])
                lx.append(float(t[2]))
                dep.append(float(t[3]))
    ua, idx = np.unique(arr_s, return_inverse=True)
    width = np.zeros(len(ua))
    width[idx] = lx
    strata = np.unique(width, return_inverse=True)[1]
    q95 = np.quantile(np.load(D / 'ks_traps_lx_rho0.2_null.npz')['d_perm'], 0.95)
    pw = power_curve(np.array(dep), idx, len(ua), strata, q95, grid, args.sims5, rng)
    out.append('depth ' + fmt('lx_rho0.2', q95, grid, pw, args.sims5))
    z = np.load(D / 'ks_exit_null.npz')
    runs = [r for r in sieve.load(argparse.Namespace(runs=[args.runs], arrays=args.arrays)) if r['kind'] in ('stealthy', 'fluid')]
    arrs = sorted({(r['kind'], r['arr']) for r in runs})
    ai = {a: i for i, a in enumerate(arrs)}
    grid8 = [0, 0.03, 0.045, 0.06, 0.075, 0.09, 0.11, 0.14, 0.18]
    for j, s in enumerate(z['sizes']):
        per = [np.zeros(0)] * len(arrs)
        for r in runs:
            if r['size'] == float(s):
                per[ai[(r['kind'], r['arr'])]] = r['dx']
        vals = np.concatenate(per)
        arr = np.concatenate([np.full(len(per[i]), i) for i in range(len(arrs))])
        q95 = np.quantile(z['perm_D'][:, j], 0.95)
        pw = power_curve(vals, arr, len(arrs), np.zeros(len(arrs), int), q95, grid8, args.sims8, rng)
        out.append(f"dx d'={s:g} " + fmt('S1', q95, grid8, pw, args.sims8))
    text = '\n'.join(out) + '\n'
    (D / 'sensitivity.txt').write_text(text)
    print(text)


if __name__ == '__main__':
    main()
