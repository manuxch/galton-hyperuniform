#!/usr/bin/env python3
"""Between-arrangement variance against the box width for the Lx-series pilot.

    analyze.py COLLECT_DIR [--classes stealthy,fluid] [--rho 0.2] [--bootstrap 2000] [--output FILE]

Reads COLLECT_DIR/<class>_rho<rho>_Lx<Lx>.arr (galton_stats --per-arrangement, as written by
launch.py collect) for every width found and, per class and observable:

  var_b(Lx)   between-arrangement variance (sample variance minus mean squared error of the
              per-arrangement values; compare_classes.py), with a percentile interval from
              resampling the arrangements of each width
  ratio       var_w / (n var_b): trajectory noise over frozen disorder in one arrangement's value
  gamma       exponent of var_b = A Lx^(-gamma), weighted least squares on the unfloored estimates
              (weights from the bootstrap spread at each width); 1 is the null of independent
              regions, larger means the frozen disorder averages out faster than area
  Lx var_b    the amplitude under the null, per width

and the difference gamma(B) - gamma(A) of the first two classes, from the same replicates.
"""
import argparse
import math
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from compare_classes import read_table, resolve  # noqa: E402

OBSERVABLES = ['var_dx@deepest', 'reached@deepest', 'trapped_fraction', 'D_eff', 'l_x', 'beta', 'v_y_fit',
               't_exit_mean']


def raw_var_b(v, se, idx):
    """Unfloored between-arrangement variance for each row of resampling indices idx (B x M)."""
    return v[idx].var(1, ddof=1) - (se[idx] ** 2).mean(1)


def fit_gamma(L, y, w, grid):
    """Weighted least squares of y = A L^(-gamma): A is linear given gamma, gamma on a grid then refined."""
    def cost(g):
        x = L ** (-g)
        A = np.sum(w * x * y) / np.sum(w * x * x)
        return np.sum(w * (y - A * x) ** 2), A
    c = [cost(g)[0] for g in grid]
    k = int(np.argmin(c))
    lo, hi = grid[max(k - 1, 0)], grid[min(k + 1, len(grid) - 1)]
    for _ in range(40):  # golden section inside the bracket
        m1, m2 = lo + 0.382 * (hi - lo), lo + 0.618 * (hi - lo)
        if cost(m1)[0] < cost(m2)[0]:
            hi = m2
        else:
            lo = m1
    g = 0.5 * (lo + hi)
    return g, cost(g)[1]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('collect', help='directory with the .arr tables of launch.py collect')
    ap.add_argument('--classes', default='stealthy,fluid')
    ap.add_argument('--rho', default='0.2')
    ap.add_argument('--observables', default=','.join(OBSERVABLES))
    ap.add_argument('--a', type=float, default=None, help='length unit of the widths (default rho^(-1/2))')
    ap.add_argument('--bootstrap', type=int, default=2000)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--output', help='write here instead of standard output')
    args = ap.parse_args()
    classes = args.classes.split(',')
    a = args.a or float(args.rho) ** -0.5
    rng = np.random.default_rng(args.seed)
    B = args.bootstrap

    tables = {}
    for c in classes:
        for p in sorted(Path(args.collect).glob(f'{c}_rho{args.rho}_Lx*.arr')):
            Lx = float(re.search(r'_Lx([0-9.]+)\.arr$', p.name).group(1))
            tables[(c, Lx)] = read_table(p)
    widths = sorted({Lx for (_, Lx) in tables})
    for c in classes:
        missing = [Lx for Lx in widths if (c, Lx) not in tables]
        if missing:
            sys.exit(f'{c}: no table for Lx = {missing}')
    if len(widths) < 2:
        sys.exit('need at least two widths')
    L = np.array(widths)
    q = L / a
    depths = tables[(classes[0], widths[0])][2]
    grid = np.linspace(-2, 5, 141)

    out = [f'# analyze.py (Lx-series pilot): {args.collect}, rho {args.rho}, a = {a:.6g}, '
           f'bootstrap {B}, seed {args.seed}',
           '# per width: observable class Lx/a M n mean var_b var_b_lo var_b_hi var_w/(n var_b) Lx*var_b',
           '# per class: observable class gamma gamma_lo gamma_hi (var_b = A Lx^-gamma)',
           f'# difference: observable gamma({classes[1]})-gamma({classes[0]}) lo hi']
    for key in resolve(args.observables.split(','), depths):
        name = key[0] + ('' if key[1] == '-' else f'@{key[1]}')
        reps = {}
        for c in classes:
            est = np.empty(len(widths))
            boot = np.empty((B, len(widths)))
            for j, Lx in enumerate(widths):
                data, _, _ = tables[(c, Lx)]
                if key not in data:
                    sys.exit(f'{c} Lx {Lx}: no observable {name}')
                v, se, n = data[key]
                ok = np.isfinite(v) & np.isfinite(se)
                v, se, n = v[ok], se[ok], n[ok]
                M = len(v)
                est[j] = raw_var_b(v, se, np.arange(M)[None, :])[0]
                boot[:, j] = raw_var_b(v, se, rng.integers(0, M, size=(B, M)))
                vw = float(np.mean(se ** 2 * n))
                vb = max(est[j], 0.0)
                lo, hi = np.quantile(np.maximum(boot[:, j], 0), [0.025, 0.975])
                noise = vw / (np.mean(n) * vb) if vb > 0 else math.inf
                out.append(f'{name} {c} {q[j]:.4g} {M} {np.mean(n):.0f} {np.mean(v):.6g} {vb:.4g} {lo:.4g} '
                           f'{hi:.4g} {noise:.3g} {L[j] * vb:.4g}')
            w = 1 / np.maximum(boot.var(0, ddof=1), 1e-300)
            g0, _ = fit_gamma(L, est, w, grid)
            gb = np.array([fit_gamma(L, boot[i], w, grid)[0] for i in range(B)])
            reps[c] = gb
            lo, hi = np.quantile(gb, [0.025, 0.975])
            out.append(f'{name} {c} gamma {g0:.3g} {lo:.3g} {hi:.3g}')
        d = reps[classes[1]] - reps[classes[0]]
        lo, hi = np.quantile(d, [0.025, 0.975])
        out.append(f'{name} difference {np.median(d):.3g} {lo:.3g} {hi:.3g}')
    text = '\n'.join(out) + '\n'
    if args.output:
        Path(args.output).write_text(text)
    else:
        sys.stdout.write(text)


if __name__ == '__main__':
    main()
