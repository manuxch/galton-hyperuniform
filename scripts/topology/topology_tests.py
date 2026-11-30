#!/usr/bin/env python3
"""Exploratory tests of the persistence descriptors on the Lx-series arrangements.

    topology_tests.py --topology TOPO_DIR --collect COLLECT_DIR --traps TRAPS_DAT --sites SITES_DIR --out DATA_DIR

TOPO_DIR is the output of alpha_persistence.py; COLLECT_DIR the per-arrangement tables of launch.py
collect; TRAPS_DAT the joined table of lx_series/traps_vs_structure.py (V traps per obstacle);
SITES_DIR the .sites files of lx_series/trap_shapes.py. Writes in DATA_DIR:

  class_separation.txt  per descriptor and width: relative difference of the class means (second
                        class over first), Cohen's d and the AUC of the descriptor as a
                        single-arrangement classifier (Mann-Whitney U / (M_A M_B))
  h1_deaths.dat         pooled density of the H1 death values (hole radii) per class
  cluster_sizes.txt     fraction of obstacles in groups of 1, 2, 3, 4+ linked by impassable gaps
  variance_scaling.txt  exponent gamma of Var over arrangements ~ Lx^-gamma for topological counts
                        per unit area (percentile interval from resampling the arrangements)
  regression.txt        per observable: R^2 within class of least-squares fits on the V-trap
                        predictors, on the persistence descriptors, and on both
  capture_clusters.txt  capture ratio per V trap (Poisson model of lx_series/trap_capture.py) with
                        the group of the trap pair as covariate, and for isolated pairs only
"""
import argparse
import sys
from pathlib import Path

import numpy as np
from scipy.stats import mannwhitneyu

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'lx_series'))
import trap_capture as tc  # noqa: E402

PH = ['h1_death_sd', 'h1_death_q99', 'big_holes_density', 'h0_death_mean', 'cluster_weighted_size',
      'frac_in_clusters_ge3', 'h1_density', 'h1_pers_mean', 'h1_death_mean']
OBS = ['trapped_fraction', 'v_y_fit', 't_exit_mean', 'D_eff', 'l_x']


def read_summary(path):
    cols = None
    rows = []
    for line in open(path):
        if line.startswith('# columns:'):
            cols = line.split(':', 1)[1].split()
        elif not line.startswith('#'):
            rows.append(line.split())
    return cols, rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for a in ('topology', 'collect', 'traps', 'sites', 'out'):
        ap.add_argument('--' + a, required=True)
    ap.add_argument('--classes', default='stealthy,fluid')
    ap.add_argument('--bootstrap', type=int, default=1000)
    ap.add_argument('--margin', type=float, default=3.0)
    args = ap.parse_args()
    A, B = args.classes.split(',')
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(1)
    cols, rows = read_summary(Path(args.topology) / 'summary.dat')
    sha = [r[0] for r in rows]
    cls = np.array([r[1] == B for r in rows])
    Lx = np.array([float(r[2]) for r in rows])
    X = {c: np.array([float(r[k]) for r in rows]) for k, c in enumerate(cols) if k >= 4}
    Ls = sorted(set(Lx))
    a = float(0.2) ** -0.5

    # --- class separation
    lines = [f'# descriptor per width (Lx/a = {", ".join(f"{L / a:.0f}" for L in Ls)}): rel_diff cohen_d auc; classes {A}, {B}',
             '# columns: descriptor then (rel_diff d auc) per width, and the mean of the first class at the widest box']
    for c in cols[4:]:
        o = []
        for L in Ls:
            s, f = X[c][(Lx == L) & ~cls], X[c][(Lx == L) & cls]
            sd = np.sqrt(0.5 * (s.var(ddof=1) + f.var(ddof=1)))
            rel = f.mean() / s.mean() - 1 if s.mean() != 0 else np.nan
            d = (f.mean() - s.mean()) / sd if sd > 0 else 0.0
            auc = mannwhitneyu(f, s).statistic / (len(s) * len(f))
            o.append(f'{rel:+.4f} {d:+.2f} {auc:.3f}')
        lines.append(f'{c} ' + ' '.join(o) + f' {X[c][(Lx == Ls[-1]) & ~cls].mean():.5g}')
    (out / 'class_separation.txt').write_text('\n'.join(lines) + '\n')

    # --- pooled H1 deaths, cluster sizes, counts per arrangement
    Ly = None
    edges = np.linspace(0.7, 2.5, 91)
    hist = {A: np.zeros(90), B: np.zeros(90)}
    nfeat = {A: 0, B: 0}
    sizes = {A: np.zeros(5), B: np.zeros(5)}
    counts = {}
    meta = {s[:16]: (c, L) for s, c, L in zip(sha, cls, Lx)}
    w2 = {s[:16]: k for k, s in enumerate(sha)} if 'w2_h1' in X else {}
    for f in sorted(Path(args.topology).glob('*.npz')):
        c, L = meta[f.stem]
        name = B if c else A
        z = np.load(f)
        h1, h0 = z['h1'], z['h0']
        if Ly is None:
            Ly = float(np.ceil(h1[:, 3].max()))
        w = h1[(h1[:, 3] >= args.margin) & (h1[:, 3] <= 74.912246 - args.margin)]
        area = L * (74.912246 - 2 * args.margin)
        hist[name] += np.histogram(w[:, 1], edges)[0]
        nfeat[name] += len(w)
        s = z['cluster_size']
        for k in (1, 2, 3):
            sizes[name][k] += k * (s == k).sum()
        sizes[name][4] += s[s >= 4].sum()
        sizes[name][0] += s.sum()
        v = {}
        for r in (1.4, 1.56, 1.7, 1.9):
            v[f'holes_death>{r}'] = (w[:, 1] > r).sum() / area
        for r in (1.1, 1.3):
            v[f'beta1({r})'] = ((w[:, 0] <= r) & (w[:, 1] > r)).sum() / area
        for r in (0.6, 0.7, 0.8, 0.95):
            v[f'beta0({r})'] = (s.sum() - (h0[:, 0] <= r).sum()) / (L * 74.912246)
        v['total_persistence'] = (w[:, 1] - w[:, 0]).sum() / area
        if w2:
            for h in ('w2_h0', 'w2_h1'):
                v[h + '^2'] = X[h][w2[f.stem]] ** 2
        counts.setdefault((name, L), []).append(v)
    mid = 0.5 * (edges[1:] + edges[:-1])
    with open(out / 'h1_deaths.dat', 'w') as f:
        f.write(f'# pooled density of H1 death values (largest empty disc of each hole, radius in d); columns: r {A} {B}\n')
        for m, ha, hb in zip(mid, hist[A] / nfeat[A] / np.diff(edges), hist[B] / nfeat[B] / np.diff(edges)):
            f.write(f'{m:.3f} {ha:.6g} {hb:.6g}\n')
    with open(out / 'cluster_sizes.txt', 'w') as f:
        f.write('# fraction of obstacles in groups linked by gaps narrower than the grain; columns: class size1 size2 size3 size4+\n')
        for name in (A, B):
            f.write(f'{name} ' + ' '.join(f'{sizes[name][k] / sizes[name][0]:.6g}' for k in (1, 2, 3, 4)) + '\n')

    # --- variance scaling
    lines = [f'# Var over arrangements of topological counts per unit area ~ Lx^-gamma; {args.bootstrap} resamplings',
             f'# columns: quantity gamma_{A} lo hi gamma_{B} lo hi diff lo hi then Lx*Var per width for {A} and for {B}']
    for q in counts[(A, Ls[0])][0]:
        g, reps, amp = {}, {}, {}
        for name in (A, B):
            xs = [np.array([v[q] for v in counts[(name, L)]]) for L in Ls]
            var = np.array([x.var(ddof=1) for x in xs])
            amp[name] = var * np.array(Ls)
            g[name] = -np.polyfit(np.log(Ls), np.log(var), 1)[0]
            reps[name] = np.array([-np.polyfit(np.log(Ls), np.log([x[rng.integers(0, len(x), len(x))].var(ddof=1)
                                                                    for x in xs]), 1)[0] for _ in range(args.bootstrap)])
        d = reps[B] - reps[A]
        qq = lambda x: ' '.join(f'{v:.3f}' for v in np.quantile(x, [0.025, 0.975]))  # noqa: E731
        lines.append(f'{q} {g[A]:.3f} {qq(reps[A])} {g[B]:.3f} {qq(reps[B])} {np.median(d):+.3f} {qq(d)} '
                     + ' '.join(f'{v:.4g}' for v in amp[A]) + ' ' + ' '.join(f'{v:.4g}' for v in amp[B]))
    (out / 'variance_scaling.txt').write_text('\n'.join(lines) + '\n')

    # --- regression of the per-arrangement observables, within class
    tr = {}
    for line in open(args.traps):
        if not line.startswith('#'):
            f = line.split()
            tr[f[2]] = [float(f[5]), float(f[6]), float(f[7])]
    obs = {}
    for p in Path(args.collect).glob('*.arr'):
        for line in open(p):
            if not line.startswith('#'):
                f = line.split()
                if f[2] in OBS:
                    obs.setdefault(f[0], {})[f[2]] = float(f[4])
    Z = {'traps': np.array([tr[s] for s in sha]), 'persistence': np.column_stack([X[c] for c in PH])}
    Z['both'] = np.column_stack([Z['traps'], Z['persistence']])
    lines = ['# R^2 of least-squares fits of each per-arrangement observable, within class and width (mean over the 8 groups)',
             '# traps: passages, V traps and accessible fraction at d = 1; persistence: ' + ', '.join(PH),
             '# columns: observable R2_traps R2_persistence R2_both']
    for o in OBS:
        y = np.array([obs[s][o] for s in sha])
        r2 = {}
        for name, z in Z.items():
            vals = []
            for L in Ls:
                for c in (False, True):
                    m = (Lx == L) & (cls == c)
                    zs = (z[m] - z[m].mean(0)) / np.where(z[m].std(0) > 0, z[m].std(0), 1)
                    D = np.column_stack([np.ones(m.sum()), zs])
                    r = y[m] - D @ np.linalg.lstsq(D, y[m], rcond=None)[0]
                    n, k = D.shape
                    vals.append(1 - (r @ r / (n - k)) / y[m].var(ddof=1))   # adjusted R^2
            r2[name] = np.mean(vals)
        lines.append(f'{o} {r2["traps"]:.3f} {r2["persistence"]:.3f} {r2["both"]:.3f}')
    (out / 'regression.txt').write_text('\n'.join(lines) + '\n')

    # --- capture per trap with the group of the pair
    rows = []
    for f in sorted(Path(args.sites).glob('*.sites')):
        h, c2 = {}, None
        for line in open(f):
            if line.startswith('# columns:'):
                c2 = line.split(':', 1)[1].split()
            elif line.startswith('# ') and ':' in line:
                k, v = line[2:].split(':', 1)
                h[k.strip()] = v.strip()
            elif not line.startswith('#'):
                break
        s = np.loadtxt(f, ndmin=2)
        s = s[s[:, c2.index('kind')] == 0]
        z = np.load(Path(args.topology) / f'{h["sha256_body"][:16]}.npz')
        lab = z['cluster'][s[:, 0].astype(int)]
        rec = {c: s[:, k] for k, c in enumerate(c2)}
        rec['csize'] = z['cluster_size'][lab].astype(float)
        rec['fluid'] = np.full(len(s), h['class'] == B, float)
        rec['Lx'] = np.full(len(s), float(h['Lx']))
        rec['N'] = np.full(len(s), float(h['trajectories']))
        rec['arr'] = np.full(len(s), h['sha256_body'][:16], dtype=object)
        rows.append(rec)
    d = {k: np.concatenate([r[k] for r in rows]) for k in rows[0]}
    keep = d['flux'] > 0
    d = {k: v[keep] for k, v in d.items()}
    y, off, c = d['captures'], np.log(d['N'] * d['flux']), d['fluid']
    Zw = np.column_stack([(d['Lx'] == w).astype(float) for w in np.unique(d['Lx'])[1:]])
    Zs = np.column_stack([tc.dummies(d['margin'], tc.MARGIN_BINS), tc.dummies(d['gap'], tc.GAP_BINS),
                          tc.dummies(np.minimum(d['clear'], 1e8), tc.CLEAR_BINS)])
    Ze = np.column_stack([(d[e] - d[e].mean()) / d[e].std() for e in tc.ENV])
    big = (d['csize'] >= 3).astype(float)
    lines = [f'# V traps whose pair belongs to a group of 3 or more: {A} {big[c == 0].mean():.5f}, {B} {big[c == 1].mean():.5f}',
             f'# capture ratio {B}/{A} per trap (Poisson, cluster-robust se); columns: model ratio se']
    for name, m, blocks in (('width+shape+surroundings', np.ones(len(y), bool), [Zw, Zs, Ze]),
                            ('+group_of_3_or_more', np.ones(len(y), bool), [Zw, Zs, Ze, big[:, None]]),
                            ('isolated_pairs_only', big == 0, [Zw, Zs, Ze])):
        D = np.column_stack([np.ones(m.sum()), c[m]] + [b[m] for b in blocks])
        beta, mu, H = tc.poisson_irls(D, y[m], off[m])
        se = tc.cluster_se(D, y[m], mu, H, d['arr'][m])
        lines.append(f'{name} {np.exp(beta[1]):.4f} {np.exp(beta[1]) * se[1]:.4f}')
    (out / 'capture_clusters.txt').write_text('\n'.join(lines) + '\n')
    print(f'wrote {out}')


if __name__ == '__main__':
    main()
