#!/usr/bin/env python3
"""Does the barrier of a V trap explain the extra capture of the fluid? (T2, part 1; Lx-series data.)

    barrier_capture.py --arrays ARRAYS_DIR --sites SITES_DIR [--p2d PERSISTENCE2D] [--half dev|confirm|all] [--output FILE]

The barrier of a V trap is the persistence of its H0 bar in the height filtration of the accessible region
(persistence2D, filtration height_exact): the height the grain must climb to reach a lower basin. It is joined,
by position, to the V sites of trap_shapes.py (SITES_DIR, one .sites file per arrangement) with their captured
grains and flux. The model is that of trap_capture.py (Poisson, cluster-robust by arrangement):

    C_t ~ Poisson(N phi_t exp(eta_t)),  eta_t = b0 + b_class [fluid] + width + shape + surroundings + neighbours
                                                       + barrier bins                          (model 5)

and exp(b_class) is the capture ratio fluid / stealthy at equal covariates. Model 4 is the same without the
barrier (it is the 1.052 [1.045, 1.059] of the lx_series test). The arrangements are split by the parity of the
first hex digit of their sha256_body: 'dev' (even) is for choosing the form of the model, 'confirm' (odd) is
read once, after the model is fixed. Barrier bins: BARRIER_BINS below.

Criterion (fixed before reading 'confirm'; the dev half gave 1.0520 without and 1.0528 with the barrier).
Hypothesis T2a: the barrier explains the extra capture of the fluid. It is supported if, on 'confirm', model 5
gives a ratio whose 95 % interval contains 1 and whose point estimate is within 0.01 of 1; it is refuted if the
interval excludes 1 and the point estimate is above 1.02, and inconclusive otherwise.
"""
import argparse
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'lx_series'))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import trap_capture as tc  # noqa: E402
from hgpaths import P2D  # noqa: E402

BARRIER_BINS = [0, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 1e9]


def barriers(p2d, obs_files):
    """{(sha[:16]): array (n, 3) of x, y, persistence} from persistence2D height_exact."""
    with tempfile.TemporaryDirectory() as t:
        t = Path(t)
        (t / 'p.in').write_text(f'filtration: height_exact\nbars_file: {t}/bars.csv\nbetti_file:\n'
                                f'summary_file: {t}/summary.csv\n')
        subprocess.run([p2d, str(t / 'p.in'), *map(str, obs_files)], check=True, capture_output=True)
        out = defaultdict(list)
        for line in (t / 'bars.csv').read_text().splitlines():
            if line.startswith('#') or line.startswith('file,'):
                continue
            f = line.split(',')
            out[f[0]].append((float(f[7]), float(f[8]), float(f[4])))
    sha = {}
    for f in obs_files:
        for l in open(f):
            if l.startswith('# sha256_body:'):
                sha[str(f)] = l.split(':')[1].strip()[:16]
                break
    return {sha[f]: np.array(v) for f, v in out.items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--arrays', required=True)
    ap.add_argument('--sites', required=True)
    ap.add_argument('--p2d', default=str(P2D), help='persistence2D executable (scripts/setup_external.sh; default: $P2D)')
    ap.add_argument('--half', default='all', choices=['dev', 'confirm', 'all'])
    ap.add_argument('--classes', default='stealthy,fluid')
    ap.add_argument('--rho-o', default='0.2', help='density directory to read from the arrays tree')
    ap.add_argument('--output')
    ap.add_argument('--by-barrier', help='write the capture probability per barrier bin and class here (exploratory)')
    args = ap.parse_args()
    A, B = args.classes.split(',')
    obs = sorted(Path(args.arrays).glob(f'*/rho{args.rho_o}/*/*.obs'))
    obs = [f for f in obs if f.parent.name in (A, B)]
    bar = barriers(args.p2d, obs)
    d = tc.read_sites(args.sites)
    keep = np.isin(d['class'], [A, B]) & (d['flux'] > 0)
    if args.half != 'all':
        parity = np.array([int(a[0], 16) % 2 for a in d['arr']])
        keep &= parity == (0 if args.half == 'dev' else 1)
    d = {k: v[keep] for k, v in d.items()}
    # barrier of each site: the bar at the site position (periodic x)
    b = np.full(len(d['x']), np.nan)
    for a in np.unique(d['arr']):
        m = np.nonzero(d['arr'] == a)[0]
        B_ = bar[a]
        Lx = d['Lx'][m[0]]
        for i in m:
            dx = np.abs(B_[:, 0] - d['x'][i])
            dx = np.minimum(dx, Lx - dx)
            dd = np.hypot(dx, B_[:, 1] - d['y'][i])
            k = dd.argmin()
            if dd[k] < 1e-3:
                b[i] = B_[k, 2]
    ok = np.isfinite(b)
    d = {k: v[ok] for k, v in d.items()}
    b = b[ok]
    y = d['captures']
    offset = np.log(d['N'] * d['flux'])
    cls = (d['class'] == B).astype(float)
    widths = np.unique(d['Lx'])
    Zw = np.column_stack([(d['Lx'] == w).astype(float) for w in widths[1:]])
    Zs = np.column_stack([tc.dummies(d['margin'], tc.MARGIN_BINS), tc.dummies(d['gap'], tc.GAP_BINS),
                          tc.dummies(np.minimum(d['clear'], 1e8), tc.CLEAR_BINS)])
    Ze = np.column_stack([(d[e] - d[e].mean()) / d[e].std() for e in tc.ENV])
    Zt = np.column_stack([(d[e] - d[e].mean()) / d[e].std() for e in tc.TRAPS])
    Zb = tc.dummies(b, BARRIER_BINS)
    models = [('width', [Zw]), ('width+shape+surroundings+neighbours', [Zw, Zs, Ze, Zt]),
              ('width+barrier', [Zw, Zb]), ('width+shape+surroundings+neighbours+barrier', [Zw, Zs, Ze, Zt, Zb])]
    out = [f'# barrier_capture.py half={args.half}: V traps {len(y)} ({int((cls == 0).sum())} {A}, {int(cls.sum())} {B}), '
           f'captures {int(y.sum())}, arrangements {len(np.unique(d["arr"]))}',
           f'# ratio = exp(beta_class) = capture probability of {B} over {A} at equal covariates; cluster-robust SE',
           '# columns: model ratio ratio_lo95 ratio_hi95 beta se z']
    for name, blocks in models:
        X = np.column_stack([np.ones(len(y)), cls] + blocks)
        beta, mu, H = tc.poisson_irls(X, y, offset)
        se = tc.cluster_se(X, y, mu, H, d['arr'])
        bb, s = beta[1], se[1]
        out.append(f'{name} {np.exp(bb):.4f} {np.exp(bb - 1.96 * s):.4f} {np.exp(bb + 1.96 * s):.4f} {bb:.5f} {s:.5f} {bb / s:.2f}')
    if args.by_barrier:
        k = np.clip(np.digitize(b, BARRIER_BINS) - 1, 0, len(BARRIER_BINS) - 2)
        lines = ['# capture probability per barrier bin (exploratory, not part of the preregistered tests)',
                 f'# p = captures / (N flux) summed over the traps of the bin; 95 % intervals cluster-robust by arrangement',
                 '# adjusted: the class ratio per bin from the full model (width+shape+surroundings+neighbours+barrier) with the',
                 '# class term replaced by class x barrier-bin terms',
                 f'# columns: barrier_lo barrier_hi traps_{A} traps_{B} p_{A} p_{B} ratio | p_{A} lo hi | p_{B} lo hi | ratio lo hi'
                 ' | adjusted ratio lo hi']
        expo = np.exp(offset)
        nb_ = len(BARRIER_BINS) - 1
        CI = np.column_stack([cls * (k == j) for j in range(nb_)])
        X = np.column_stack([np.ones(len(y)), CI, Zw, Zs, Ze, Zt, Zb])
        beta, mu, H = tc.poisson_irls(X, y, offset)
        se = tc.cluster_se(X, y, mu, H, d['arr'])
        adj = [tuple(np.exp(beta[1 + j] + q * 1.96 * se[1 + j]) for q in (0, -1, 1)) for j in range(nb_)]
        for j in range(len(BARRIER_BINS) - 1):
            m = k == j
            (pa, pal, pah), (pb, pbl, pbh), (r, rl, rh) = tc.class_rates(y[m], expo[m], cls[m], d['arr'][m])
            na, nb = int(((cls == 0) & m).sum()), int(((cls == 1) & m).sum())
            lines.append(f'{BARRIER_BINS[j]} {BARRIER_BINS[j + 1]:g} {na} {nb} {pa:.5g} {pb:.5g} {r:.4f} | '
                         f'{pa:.5g} {pal:.5g} {pah:.5g} | {pb:.5g} {pbl:.5g} {pbh:.5g} | {r:.4f} {rl:.4f} {rh:.4f} | '
                         f'{adj[j][0]:.4f} {adj[j][1]:.4f} {adj[j][2]:.4f}')
        Path(args.by_barrier).write_text('\n'.join(lines) + '\n')
    text = '\n'.join(out) + '\n'
    if args.output:
        Path(args.output).write_text(text)
    sys.stdout.write(text)


if __name__ == '__main__':
    main()
