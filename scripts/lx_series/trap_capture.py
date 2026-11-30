#!/usr/bin/env python3
"""Capture probability of each V trap against its shape and surroundings, and the class difference.

    trap_capture.py SITES_DIR [--classes stealthy,fluid] [--output FILE] [--table FILE]

SITES_DIR holds the .sites files of trap_shapes.py. Only V sites are used. For each trap t of
arrangement m (class c, width L), with N_m trajectories, C_t captured grains and flux phi_t (the
fraction of the grains of m not trapped above t), the capture probability of a grain that reaches
its height is p_t = C_t / (N_m phi_t). The fitted model is a Poisson regression

    C_t ~ Poisson(N_m phi_t exp(eta_t)),   eta_t = beta_0 + beta_c [c = second class] + sum_k beta_k z_tk

with z_t, cumulatively per model: the width (one indicator per L); the shape (indicators of the bins
of margin, gap and clearance); the surroundings (up and down obstacle counts within 2, 4 and 8 d,
standardized); the neighbouring V traps (other V traps within 1.5 and 3 d, above and below,
standardized). exp(beta_c) is the ratio of capture probabilities of the second class to the first
at equal z. Standard errors are cluster-robust (sandwich, clustered by arrangement), because the
traps of one arrangement share its grains. --table writes the class means of every descriptor.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

MARGIN_BINS = [0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 60, 91]
GAP_BINS = [0, 0.4, 0.6, 0.7, 0.8, 0.9, 1.01]
CLEAR_BINS = [0, 2, 2.5, 3, 4, 6, 10, 1e9]
ENV = ['up2', 'down2', 'up4', 'down4', 'up8', 'down8']
TRAP_RADII = (1.5, 3)
TRAPS = ['vup1.5', 'vdown1.5', 'vup3', 'vdown3']


def read_sites(d):
    rows = []
    for f in sorted(Path(d).glob('*.sites')):
        h, cols = {}, None
        for line in open(f):
            if line.startswith('# columns:'):
                cols = line.split(':', 1)[1].split()
            elif line.startswith('# ') and ':' in line:
                k, v = line[2:].split(':', 1)
                h[k.strip()] = v.strip()
            elif not line.startswith('#'):
                break
        a = np.loadtxt(f, ndmin=2)
        a = a[a[:, cols.index('kind')] == 0]
        rec = {c: a[:, k] for k, c in enumerate(cols)}
        Lx, Ly = float(h['Lx']), float(h['Ly'])
        xy = np.column_stack([rec['x'] % Lx, rec['y']])
        tree = cKDTree(xy, boxsize=[Lx, 10 * Ly])
        for r in TRAP_RADII:
            up, down = np.zeros(len(a)), np.zeros(len(a))
            for t, nb in enumerate(tree.query_ball_point(xy, r)):
                nb = [k for k in nb if k != t]
                up[t] = sum(xy[k, 1] > xy[t, 1] for k in nb)
                down[t] = len(nb) - up[t]
            rec[f'vup{r:g}'], rec[f'vdown{r:g}'] = up, down
        rec['class'] = np.full(len(a), h['class'], dtype=object)
        rec['Lx'] = np.full(len(a), float(h['Lx']))
        rec['N'] = np.full(len(a), float(h['trajectories']))
        rec['arr'] = np.full(len(a), h['sha256_body'][:16], dtype=object)
        rows.append(rec)
    return {k: np.concatenate([r[k] for r in rows]) for k in rows[0]}


def dummies(x, edges):
    k = np.clip(np.digitize(x, edges) - 1, 0, len(edges) - 2)
    return np.column_stack([(k == j).astype(float) for j in range(1, len(edges) - 1)])


def poisson_irls(X, y, offset, iters=50):
    beta = np.zeros(X.shape[1])
    beta[0] = np.log(max(y.sum(), 1e-12) / np.exp(offset).sum())
    for _ in range(iters):
        mu = np.exp(offset + X @ beta)
        H = X.T @ (X * mu[:, None])
        step = np.linalg.solve(H, X.T @ (y - mu))
        beta += step
        if np.max(np.abs(step)) < 1e-10:
            break
    return beta, np.exp(offset + X @ beta), H


def cluster_se(X, y, mu, H, groups):
    S = X * (y - mu)[:, None]
    _, inv = np.unique(groups, return_inverse=True)
    G = np.zeros((inv.max() + 1, X.shape[1]))
    np.add.at(G, inv, S)
    Hi = np.linalg.inv(H)
    return np.sqrt(np.diag(Hi @ (G.T @ G) @ Hi))


def class_rates(y, expo, cls, groups):
    """Rate y / expo of each class (0, 1) and the ratio class 1 over class 0, each with a 95 % interval from a
    Poisson fit with cluster-robust errors by groups: (p0, lo, hi), (p1, lo, hi), (ratio, lo, hi)."""
    out = []
    off = np.log(expo)
    for c in (0, 1):
        m = cls == c
        X = np.ones((m.sum(), 1))
        beta, mu, H = poisson_irls(X, y[m], off[m])
        s = cluster_se(X, y[m], mu, H, groups[m])[0]
        out.append(tuple(np.exp(beta[0] + k * 1.96 * s) for k in (0, -1, 1)))
    X = np.column_stack([np.ones(len(y)), cls])
    beta, mu, H = poisson_irls(X, y, off)
    s = cluster_se(X, y, mu, H, groups)[1]
    out.append(tuple(np.exp(beta[1] + k * 1.96 * s) for k in (0, -1, 1)))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('sites')
    ap.add_argument('--classes', default='stealthy,fluid')
    ap.add_argument('--output')
    ap.add_argument('--table')
    ap.add_argument('--by-margin', help='write capture probability per margin bin and class here')
    ap.add_argument('--bootstrap', type=int, default=500, help='replicates over arrangements for --by-margin')
    args = ap.parse_args()
    A, B = args.classes.split(',')
    d = read_sites(args.sites)
    keep = np.isin(d['class'], [A, B]) & (d['flux'] > 0)
    d = {k: v[keep] for k, v in d.items()}
    y = d['captures']
    offset = np.log(d['N'] * d['flux'])
    cls = (d['class'] == B).astype(float)
    widths = np.unique(d['Lx'])
    Zw = np.column_stack([(d['Lx'] == w).astype(float) for w in widths[1:]]) if len(widths) > 1 else np.zeros((len(y), 0))
    Zs = np.column_stack([dummies(d['margin'], MARGIN_BINS), dummies(d['gap'], GAP_BINS),
                          dummies(np.minimum(d['clear'], 1e8), CLEAR_BINS)])
    Ze = np.column_stack([(d[e] - d[e].mean()) / d[e].std() for e in ENV])
    Zt = np.column_stack([(d[e] - d[e].mean()) / d[e].std() for e in TRAPS])
    models = [('width', [Zw]), ('width+shape', [Zw, Zs]), ('width+shape+surroundings', [Zw, Zs, Ze]),
              ('width+shape+surroundings+neighbour_traps', [Zw, Zs, Ze, Zt])]
    out = [f'# trap_capture.py {args.sites}: V traps {len(y)} ({int((cls == 0).sum())} {A}, {int(cls.sum())} {B}), '
           f'captures {int(y.sum())}',
           f'# ratio = exp(beta_class): capture probability of {B} over {A} at equal covariates; '
           'cluster-robust standard errors (by arrangement)',
           '# columns: model ratio ratio_lo95 ratio_hi95 beta se z']
    for name, blocks in models:
        X = np.column_stack([np.ones(len(y)), cls] + blocks)
        beta, mu, H = poisson_irls(X, y, offset)
        se = cluster_se(X, y, mu, H, d['arr'])
        b, s = beta[1], se[1]
        out.append(f'{name} {np.exp(b):.4f} {np.exp(b - 1.96 * s):.4f} {np.exp(b + 1.96 * s):.4f} {b:.5f} {s:.5f} {b / s:.2f}')
        if name.endswith('neighbour_traps'):
            k0 = 2 + Zw.shape[1] + Zs.shape[1]
            for e, bb, ss in zip(ENV + TRAPS, beta[k0:], se[k0:]):
                out.append(f'# {e}: beta per sd {bb:+.4f} +- {ss:.4f}')
    text = '\n'.join(out) + '\n'
    if args.output:
        Path(args.output).write_text(text)
    sys.stdout.write(text)
    if args.table:
        lines = [f'# class means of the V-trap descriptors ({A}, {B}) and relative difference',
                 '# columns: descriptor mean_A mean_B rel_diff sd_A sd_B']
        for k in ['gap', 'tilt', 'margin', 'clear', 'y'] + ENV + TRAPS:
            a, bv = d[k][cls == 0], d[k][cls == 1]
            if k == 'clear':
                a, bv = np.minimum(a, 20), np.minimum(bv, 20)
            lines.append(f'{k} {a.mean():.5g} {bv.mean():.5g} {bv.mean() / a.mean() - 1:+.4f} {a.std():.4g} {bv.std():.4g}')
        p = y / np.exp(offset)
        lines.append(f'p_capture {p[cls == 0].mean():.5g} {p[cls == 1].mean():.5g} '
                     f'{p[cls == 1].mean() / p[cls == 0].mean() - 1:+.4f} {p[cls == 0].std():.4g} {p[cls == 1].std():.4g}')
        Path(args.table).write_text('\n'.join(lines) + '\n')
    if args.by_margin:
        by_margin(d, cls, y, np.exp(offset), A, B, args.by_margin, args.bootstrap)


def by_margin(d, cls, y, expo, A, B, path, nboot):
    """Per margin bin: trap fraction and pooled capture probability sum(C) / sum(N phi) per class, and
    their ratio with a percentile interval from resampling the arrangements of each class."""
    k = np.clip(np.digitize(d['margin'], MARGIN_BINS) - 1, 0, len(MARGIN_BINS) - 2)
    nb = len(MARGIN_BINS) - 1
    arrs, inv = np.unique(d['arr'], return_inverse=True)
    C = np.zeros((len(arrs), nb))
    E = np.zeros((len(arrs), nb))
    T = np.zeros((len(arrs), nb))
    np.add.at(C, (inv, k), y)
    np.add.at(E, (inv, k), expo)
    np.add.at(T, (inv, k), 1)
    arr_cls = np.zeros(len(arrs))
    arr_cls[inv] = cls
    rng = np.random.default_rng(1)
    idx = {c: np.nonzero(arr_cls == c)[0] for c in (0, 1)}
    p = {c: C[idx[c]].sum(0) / E[idx[c]].sum(0) for c in (0, 1)}
    reps = []
    for _ in range(nboot):
        q = {}
        for c in (0, 1):
            j = rng.choice(idx[c], len(idx[c]))
            q[c] = C[j].sum(0) / E[j].sum(0)
        reps.append(q[1] / q[0])
    lo, hi = np.quantile(np.array(reps), [0.025, 0.975], axis=0)
    lines = [f'# capture probability per V trap by stability margin (degrees); classes {A}, {B}; '
             f'ratio {B}/{A} with a 95 % interval from {nboot} resamplings of the arrangements',
             f'# columns: margin_lo margin_hi traps_{A} traps_{B} frac_{A} frac_{B} p_{A} p_{B} ratio lo hi']
    for b in range(nb):
        tA, tB = T[idx[0], b].sum(), T[idx[1], b].sum()
        lines.append(f'{MARGIN_BINS[b]} {MARGIN_BINS[b + 1]} {tA:.0f} {tB:.0f} {tA / T[idx[0]].sum():.4f} '
                     f'{tB / T[idx[1]].sum():.4f} {p[0][b]:.5g} {p[1][b]:.5g} {p[1][b] / p[0][b]:.4f} {lo[b]:.4f} {hi[b]:.4f}')
    Path(path).write_text('\n'.join(lines) + '\n')


if __name__ == '__main__':
    main()
