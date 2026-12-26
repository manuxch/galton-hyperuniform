#!/usr/bin/env python3
"""EX_TRI analysis (descriptive): the triangular lattice against the stealthy and fluid classes of EX.

    ex_tri.py [--outdir data/ex] [--boot 2000] [--perm 20000]

Reads (read-only) the 300 runs of EX (runs/ex, through ex_load/ex_common) and the 60 runs of EX_TRI (runs/ex_tri,
ex_tri_load). The lattice is ONE arrangement: the replicate of its statistics is the SEED (20 seeds x 2000 grains per rate);
the replicate of the classes is the ARRANGEMENT (10 each, 5 seeds pooled). The two uncertainties are not the same thing
and there is NO permutation test between arrangements here.

Writes ex_tri_* files in outdir:
  ex_tri_seeds.tsv                per-run values (rate, seed index, transmission, mean/sd/kurtosis of dx, mean/sd of ln t)
  ex_tri_moments.tsv / .txt       tri vs classes: values, uncertainties, range over arrangements, position of the tri
  ex_tri_{dx,t}_density.tsv       density of dx / log10 t (mean over seeds of the per-seed histogram, SE over seeds) + classes
  ex_tri_{dx,t}_ecdf.tsv          ECDFs and F_tri - F_class with the seed-bootstrap band and the envelope of the 20 arrangements
  ex_tri_ks.tsv                   KS D of the pooled tri against each pooled class; seed bootstrap; seed-label permutation p
Seeds of the random numbers: bootstrap 20261211, permutation 20261212 (std::mt19937-free: numpy default_rng PCG64).
"""
import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hgpaths import DATA  # noqa: E402
import ex_common as C  # noqa: E402
import ex_load as L  # noqa: E402
import ex_stats as S  # noqa: E402
import ex_tri_load as TL  # noqa: E402

SEED_BOOT, SEED_PERM = 20261211, 20261212
GRID_DX = np.arange(-60.0, 60.01, 0.5)
GRID_LT = np.arange(1.7, 3.6001, 0.01)


def tri_by_rate(T):
    """P[rate] = list over seeds (k order) of dict(dx, t, n_exit)."""
    P = {}
    for rate in C.RATES:
        rr = sorted([r for r in T['runs'] if r['rate'] == rate], key=lambda r: r['k'])
        P[rate] = [dict(dx=r['dx_inj'][~r['trapped']], t=r['t_exit'][~r['trapped']], n_exit=int((~r['trapped']).sum())) for r in rr]
    return P


def ks_exact(x, y):
    """Two-sample KS statistic D (exact, with ties)."""
    x, y = np.sort(x), np.sort(y)
    pts = np.concatenate([x, y])
    return np.abs(np.searchsorted(x, pts, 'right') / len(x) - np.searchsorted(y, pts, 'right') / len(y)).max()


def arr_values(g):
    """Per-arrangement values (10 each) of the scalars compared with the lattice, from the grouped dict g."""
    v = {}
    v['mean_dx'] = np.array([x.mean() for x in g['dx']])
    v['sd_dx'] = np.array([x.std(ddof=1) for x in g['dx']])
    v['exkurt_dx'] = np.array([S.moments([x])[4] for x in g['dx']])
    v['transm'] = g['n_exit'] / g['n_total']
    v['mean_lnt'] = np.array([np.log(t).mean() for t in g['t']])
    v['sd_lnt'] = np.array([np.log(t).std(ddof=1) for t in g['t']])
    v['q50_t'] = np.array([np.quantile(t, 0.5) for t in g['t']])
    v['q99_t'] = np.array([np.quantile(t, 0.99) for t in g['t']])
    return v


def seed_values(seeds):
    """Per-seed values (20) of the same scalars for the lattice."""
    v = {}
    v['mean_dx'] = np.array([s['dx'].mean() for s in seeds])
    v['sd_dx'] = np.array([s['dx'].std(ddof=1) for s in seeds])
    v['exkurt_dx'] = np.array([S.moments([s['dx']])[4] for s in seeds])
    v['transm'] = np.array([s['n_exit'] / C.ex_load.N_GRAINS for s in seeds])
    v['mean_lnt'] = np.array([np.log(s['t']).mean() for s in seeds])
    v['sd_lnt'] = np.array([np.log(s['t']).std(ddof=1) for s in seeds])
    v['q50_t'] = np.array([np.quantile(s['t'], 0.5) for s in seeds])
    v['q99_t'] = np.array([np.quantile(s['t'], 0.99) for s in seeds])
    return v


def pooled_stats(seeds, idx=None):
    """Pooled-grain statistics of the lattice (list of seeds, optionally resampled): dict like arr_values for one pooled sample."""
    if idx is None:
        idx = range(len(seeds))
    dx = [seeds[i]['dx'] for i in idx]
    t = np.concatenate([seeds[i]['t'] for i in idx])
    n_exit = sum(seeds[i]['n_exit'] for i in idx)
    n, m, sd, sk, ku = S.moments(dx)
    return dict(n_exit=n_exit, mean_dx=m, sd_dx=sd, skew_dx=sk, exkurt_dx=ku, transm=n_exit / (len(idx) * L.N_GRAINS),
                mean_lnt=np.log(t).mean(), sd_lnt=np.log(t).std(ddof=1), q50_t=np.quantile(t, 0.5), q99_t=np.quantile(t, 0.99))


def class_pooled_stats(g):
    dx = g['dx']
    t = np.concatenate(g['t'])
    n, m, sd, sk, ku = S.moments(dx)
    return dict(n_exit=n, mean_dx=m, sd_dx=sd, skew_dx=sk, exkurt_dx=ku, transm=float(g['n_exit'].sum() / g['n_total'].sum()),
                mean_lnt=np.log(t).mean(), sd_lnt=np.log(t).std(ddof=1), q50_t=np.quantile(t, 0.5), q99_t=np.quantile(t, 0.99))


def class_boot_se(g, B, rng):
    """Bootstrap SE over the 10 arrangements of the pooled statistics (as ex_stats.py)."""
    keys = None
    out = []
    for b in range(B):
        idx = rng.integers(0, C.NARR, C.NARR)
        gg = dict(dx=[g['dx'][i] for i in idx], t=[g['t'][i] for i in idx], n_exit=g['n_exit'][idx], n_total=g['n_total'][idx])
        s = class_pooled_stats(gg)
        keys = keys or list(s)
        out.append([s[k] for k in keys])
    return dict(zip(keys, np.std(out, axis=0, ddof=1)))


def ecdf_on(x, grid):
    return np.searchsorted(np.sort(x), grid, side='right') / len(x)


def seed_cum_counts(seeds_vals, pts):
    """(n_seeds, n_pts) number of grains of each seed <= pts."""
    return np.array([np.searchsorted(np.sort(v), pts, side='right') for v in seeds_vals], float)


def ks_seed_boot(cnt, n, Fc, B, rng, batch=100):
    """Seed bootstrap of D(pooled lattice, fixed class ECDF Fc on the same points): resample the seeds with replacement."""
    Ds = np.empty(B)
    ns = len(n)
    for s in range(0, B, batch):
        b = min(batch, B - s)
        W = np.array([np.bincount(rng.integers(0, ns, ns), minlength=ns) for _ in range(b)], float)
        Ds[s:s + b] = np.abs((W @ cnt) / (W @ n)[:, None] - Fc).max(axis=1)
    return Ds


def ks_seed_perm(cnt_all, n_all, n_tri, Nperm, rng, batch=100):
    """Permutation of the SEED labels (units = seeds, tri 20 units + class 50 units): D between the pooled grains of a random
    group of n_tri seeds and the pooled grains of the rest, at the evaluation points of cnt_all (units x points). Returns D_obs
    (first n_tri units = lattice) and the null."""
    U = len(n_all)

    def D(L):
        A = (L @ cnt_all) / (L @ n_all)[:, None]
        Bq = ((1 - L) @ cnt_all) / ((1 - L) @ n_all)[:, None]
        return np.abs(A - Bq).max(axis=1)
    lab = np.zeros((1, U))
    lab[0, :n_tri] = 1
    d_obs = D(lab)[0]
    null = np.empty(Nperm)
    for s in range(0, Nperm, batch):
        b = min(batch, Nperm - s)
        Lm = np.zeros((b, U))
        for i in range(b):
            Lm[i, rng.choice(U, n_tri, replace=False)] = 1
        null[s:s + b] = D(Lm)
    return d_obs, null


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--outdir', default=str(DATA / 'ex'))
    ap.add_argument('--boot', type=int, default=2000)
    ap.add_argument('--perm', type=int, default=20000)
    args = ap.parse_args()
    out = Path(args.outdir)
    D = L.load_ex()
    T = TL.load_tri()
    G = C.grouped(D)
    P = tri_by_rate(T)
    prov = L.provenance([__file__, C.__file__, L.__file__, TL.__file__, S.__file__]) + L.input_provenance(D) + TL.input_provenance(T)
    prov = [p for p in prov]
    rng_b = np.random.default_rng(SEED_BOOT)
    rng_p = np.random.default_rng(SEED_PERM)
    # ----------------------------------------------------------------------------------------- scalars
    NAMES = ['mean_dx', 'sd_dx', 'skew_dx', 'exkurt_dx', 'transm', 'mean_lnt', 'sd_lnt', 'q50_t', 'q99_t']
    ARRN = ['mean_dx', 'sd_dx', 'exkurt_dx', 'transm', 'mean_lnt', 'sd_lnt', 'q50_t', 'q99_t']
    rows, txt, M = [], [], {}
    seed_rows = []
    for rate in C.RATES:
        seeds = P[rate]
        sv = seed_values(seeds)
        for k, s in enumerate(seeds):
            seed_rows.append((rate, k, s['n_exit'], sv['transm'][k], sv['mean_dx'][k], sv['sd_dx'][k], sv['exkurt_dx'][k], sv['mean_lnt'][k], sv['sd_lnt'][k]))
        full = pooled_stats(seeds)
        B = np.array([[pooled_stats(seeds, rng_b.integers(0, len(seeds), len(seeds)))[k] for k in NAMES] for _ in range(args.boot)])
        se = dict(zip(NAMES, B.std(axis=0, ddof=1)))
        M[('tri', rate)] = dict(val=full, se=se, seed_sd={k: sv[k].std(ddof=1) for k in ARRN}, arr=None, n=len(seeds))
        for k in NAMES:
            rows.append(('triangular', rate, k, full[k], se[k], sv[k].std(ddof=1) if k in sv else np.nan, np.nan, np.nan, np.nan))
        for cls in C.CLASSES:
            g = G[(cls, rate)]
            cv = class_pooled_stats(g)
            cse = class_boot_se(g, args.boot, rng_b)
            av = arr_values(g)
            M[(cls, rate)] = dict(val=cv, se=cse, arr=av)
            for k in NAMES:
                lo, hi = (av[k].min(), av[k].max()) if k in av else (np.nan, np.nan)
                rows.append((cls, rate, k, cv[k], cse[k], av[k].std(ddof=1) if k in av else np.nan, lo, hi, np.nan))
    # position of the lattice among the 20 arrangements (pooled 5 seeds each), per scalar
    pos = {}
    for rate in C.RATES:
        for k in ARRN:
            a = np.concatenate([M[(c, rate)]['arr'][k] for c in C.CLASSES])
            sv = seed_values(P[rate])[k]
            tri = M[('tri', rate)]['val'][k]
            pos[(rate, k)] = (int((a < tri).sum()), a.min(), a.max(), a.mean(), a.std(ddof=1), tri, sv.std(ddof=1))
    with open(out / 'ex_tri_moments.tsv', 'w') as f:
        f.write('# EX_TRI (descriptive): scalar statistics of the lattice (pooled 20 seeds) and of the two EX classes (pooled 10 arrangements)\n')
        f.write('\n'.join(prov) + '\n')
        f.write(f'# bootstrap: lattice over its 20 seeds, classes over their 10 arrangements, B = {args.boot}, seed {SEED_BOOT}; SE = sd of the B values\n')
        f.write('# columns: group feed_rate statistic value se_boot sd_between_replicates range_lo range_hi\n')
        f.write('# sd_between_replicates: lattice = sd between its seeds (one seed = 2000 grains); class = sd between the 10 arrangements (5 seeds pooled each); range_lo/hi: min/max over the 10 arrangements (class only)\n')
        for r in rows:
            f.write(f'{r[0]} {r[1]:g} {r[2]} ' + ' '.join('nan' if np.isnan(v) else f'{v:.6g}' for v in r[3:8]) + '\n')
    with open(out / 'ex_tri_seeds.tsv', 'w') as f:
        f.write('# EX_TRI per-run values of the lattice (descriptive); dx and t of the grains that exit\n')
        f.write('\n'.join(prov) + '\n')
        f.write('# columns: feed_rate seed_index n_exit transmission mean_dx sd_dx exkurt_dx mean_lnt sd_lnt\n')
        for r in seed_rows:
            f.write(f'{r[0]:g} {r[1]} {r[2]} ' + ' '.join(f'{v:.6g}' for v in r[3:]) + '\n')
    # text summary
    txt.append('# EX_TRI summary (descriptive). lattice: pooled 20 seeds, SE = seed bootstrap; classes: pooled 10 arrangements, SE = arrangement bootstrap')
    for rate in C.RATES:
        txt.append(f'## feed rate {rate:.9f}')
        for grp in ('triangular', 'stealthy', 'fluid'):
            key = 'tri' if grp == 'triangular' else grp
            v, se = M[(key, rate)]['val'], M[(key, rate)]['se']
            txt.append(f'{grp:10s} ' + ' '.join(f'{k}={v[k]:.5g}({se[k]:.2g})' for k in NAMES) + f' n_exit={v["n_exit"]}')
        for k in ARRN:
            p = pos[(rate, k)]
            txt.append(f'  position {k}: lattice {p[5]:.5g} (sd between seeds {p[6]:.3g}); {p[0]} of the 20 EX arrangements are below; range of the 20 arrangements [{p[1]:.5g}, {p[2]:.5g}], mean {p[3]:.5g}, sd {p[4]:.3g}')
    # ----------------------------------------------------------------------------------------- density and ECDF
    for obs, edges, tag, grid in (('dx', np.arange(-60, 60.01, 2.0), 'dx', GRID_DX), ('t', np.arange(1.6, 4.0001, 0.05), 't', GRID_LT)):
        tr = (lambda a: a) if obs == 'dx' else np.log10
        cen = 0.5 * (edges[1:] + edges[:-1])
        w = edges[1] - edges[0]
        dcols, ecols = [], []
        for rate in C.RATES:
            seeds = P[rate]
            H = np.array([np.histogram(tr(s[obs]), edges)[0] / (len(s[obs]) * w) for s in seeds])
            dcols += [H.mean(axis=0), H.std(axis=0, ddof=1) / np.sqrt(len(seeds))]
            for cls in C.CLASSES:
                Hc = np.array([np.histogram(tr(a), edges)[0] / (len(a) * w) for a in G[(cls, rate)][obs]])
                dcols += [Hc.mean(axis=0), Hc.std(axis=0, ddof=1) / np.sqrt(C.NARR)]
            # ECDFs on the grid
            xs_t = [tr(s[obs]) for s in seeds]
            cnt_t = np.array([np.searchsorted(np.sort(x), grid, side='right') for x in xs_t], float)
            n_t = np.array([len(x) for x in xs_t], float)
            F_t = cnt_t.sum(axis=0) / n_t.sum()
            Fc = {}
            for cls in C.CLASSES:
                Fc[cls] = ecdf_on(tr(np.concatenate(G[(cls, rate)][obs])), grid)
            # seed bootstrap band of F_tri
            Wb = np.array([np.bincount(rng_b.integers(0, len(seeds), len(seeds)), minlength=len(seeds)) for _ in range(args.boot)], float)
            Fb = (Wb @ cnt_t) / (Wb @ n_t)[:, None]
            # envelope of the 20 arrangements against the rest of their own class (leave-one-out)
            env = []
            for cls in C.CLASSES:
                arrs = [tr(a) for a in G[(cls, rate)][obs]]
                cn = np.array([np.searchsorted(np.sort(x), grid, side='right') for x in arrs], float)
                nn = np.array([len(x) for x in arrs], float)
                for i in range(C.NARR):
                    rest = np.ones(C.NARR, bool)
                    rest[i] = False
                    env.append(cn[i] / nn[i] - cn[rest].sum(axis=0) / nn[rest].sum())
            env = np.array(env)
            cols = [F_t, Fc['stealthy'], Fc['fluid']]
            for cls in C.CLASSES:
                cols += [F_t - Fc[cls], np.quantile(Fb - Fc[cls], 0.025, axis=0), np.quantile(Fb - Fc[cls], 0.975, axis=0)]
            cols += [env.min(axis=0), env.max(axis=0)]
            ecols += cols
        with open(out / f'ex_tri_{tag}_density.tsv', 'w') as f:
            f.write('\n'.join(prov) + '\n')
            f.write(f"# density (per unit {'dx' if obs == 'dx' else 'log10 t'}) of the grains that exit; lattice: mean over its 20 seeds of the per-seed histogram, SE = sd/sqrt(20); classes: as ex_{tag}_density.tsv (mean over the 10 arrangements, SE = sd/sqrt(10)); ex_tri.py\n")
            f.write('# columns: x_centre then, for each rate, tri mean/se, stealthy mean/se, fluid mean/se\n')
            for k, cc in enumerate(cen):
                f.write(f'{cc:.4f} ' + ' '.join(f'{c[k]:.6g}' for c in dcols) + '\n')
        with open(out / f'ex_tri_{tag}_ecdf.tsv', 'w') as f:
            f.write('\n'.join(prov) + '\n')
            f.write(f"# ECDF of the pooled grains that exit on a grid of {'dx (units of d)' if obs == 'dx' else 'log10 t_exit'}: lattice (Ft), stealthy (Fs), fluid (Ff); differences Ft-Fs and Ft-Ff with the 2.5/97.5 percentiles of the SEED bootstrap of Ft ({args.boot} resamplings of the 20 seeds, class ECDF fixed: seed variability only); "
                    'env_lo/hi = min/max over the 20 EX arrangements of F_arrangement - F_(rest of its own class, 9 arrangements); ex_tri.py\n')
            f.write('# columns: x ' + ' '.join(f'Ft_{C.RATE_TAG[r]} Fs_{C.RATE_TAG[r]} Ff_{C.RATE_TAG[r]} dts_{C.RATE_TAG[r]} dts_lo_{C.RATE_TAG[r]} dts_hi_{C.RATE_TAG[r]} dtf_{C.RATE_TAG[r]} dtf_lo_{C.RATE_TAG[r]} dtf_hi_{C.RATE_TAG[r]} env_lo_{C.RATE_TAG[r]} env_hi_{C.RATE_TAG[r]}' for r in C.RATES) + '\n')
            for k, g in enumerate(grid):
                f.write(f'{g:.4f} ' + ' '.join(f'{c[k]:.6f}' for c in ecols) + '\n')
    # ----------------------------------------------------------------------------------------- KS by seeds
    ks_rows = []
    for obs in ('dx', 't'):
        tr = (lambda a: a) if obs == 'dx' else np.log10
        for rate in C.RATES:
            seeds = P[rate]
            xs_t = [tr(s[obs]) for s in seeds]
            xt = np.concatenate(xs_t)
            for cls in C.CLASSES:
                g = G[(cls, rate)]
                arrs = [tr(a) for a in g[obs]]
                xc = np.concatenate(arrs)
                d_obs = ks_exact(xt, xc)
                pts = np.unique(np.concatenate([xt, xc]))
                cnt = seed_cum_counts(xs_t, pts)
                n = np.array([len(x) for x in xs_t], float)
                Fc = np.searchsorted(np.sort(xc), pts, side='right') / len(xc)
                Db = ks_seed_boot(cnt, n, Fc, args.boot, rng_b)
                # per-seed D of each single seed (2000 grains) against the pooled class
                Dseed = np.array([ks_exact(x, xc) for x in xs_t])
                # seed-label permutation: units = 20 lattice seeds + the 50 seeds of the class (5 per arrangement)
                rr = [r for r in D['runs'] if r['cls'] == cls and r['rate'] == rate]
                xs_c = [tr(r['dx_inj'][~r['trapped']] if obs == 'dx' else r['t_exit'][~r['trapped']]) for r in sorted(rr, key=lambda r: (r['arr'], r['k']))]
                assert len(xs_c) == 50
                allx = xs_t + xs_c
                cnt_all = seed_cum_counts(allx, pts)
                n_all = np.array([len(x) for x in allx], float)
                d_chk, null = ks_seed_perm(cnt_all, n_all, len(xs_t), args.perm, rng_p)
                assert abs(d_chk - d_obs) < 1e-9, (d_chk, d_obs)
                p_seed = (1 + np.sum(null >= d_obs - 1e-12)) / (1 + args.perm)
                # yardstick: each EX arrangement (5 seeds pooled) against the rest of its own class (9 arrangements)
                Da = []
                for i in range(C.NARR):
                    rest = np.concatenate([arrs[j] for j in range(C.NARR) if j != i])
                    Da.append(ks_exact(arrs[i], rest))
                ks_rows.append((obs, rate, cls, d_obs, np.quantile(Db, 0.025), np.quantile(Db, 0.975), np.median(Dseed), Dseed.min(), Dseed.max(),
                                p_seed, np.median(null), np.quantile(null, 0.95), min(Da), np.median(Da), max(Da), len(xt), len(xc)))
    with open(out / 'ex_tri_ks.tsv', 'w') as f:
        f.write('# EX_TRI KS of the pooled lattice grains against each pooled class (descriptive). THE REPLICATE IS THE SEED: the comparison does NOT include the variability between arrangements (EX: 1.35-1.8 d between arrangements against 0.11-0.16 d between seeds in the mean of dx)\n')
        f.write('\n'.join(prov) + '\n')
        f.write(f'# D = KS distance (exact, with ties) of the pooled lattice (20 seeds) to the pooled class (10 arrangements). D_lo/hi: 2.5/97.5 percentiles of D under {args.boot} seed bootstraps of the lattice (class ECDF fixed). Dseed_*: D of each single seed (2000 grains) to the pooled class (median, min, max).\n')
        f.write(f'# p_seed: permutation of the seed labels among the 70 seeds (20 lattice + 50 of the class), {args.perm} random groups of 20 seeds (seed {SEED_PERM}). Under this null the groups of 20 seeds mix arrangements, so the null spread is SMALLER than that of a single arrangement: p_seed is anticonservative for a one-arrangement sample (a lower bound of the p of the question).\n')
        f.write('# Darr_*: D of each of the 10 EX arrangements (5 seeds pooled) against the rest of its own class (9 arrangements): min, median, max (a yardstick of arrangement-to-arrangement distance; 5 seeds, so noisier than the lattice sample of 20).\n')
        f.write('# columns: observable feed_rate class D D_lo D_hi Dseed_med Dseed_min Dseed_max p_seed null_median null_95 Darr_min Darr_med Darr_max n_lattice n_class\n')
        for r in ks_rows:
            f.write(f'{r[0]} {r[1]:.9f} {r[2]} ' + ' '.join(f'{v:.6g}' for v in r[3:15]) + f' {r[15]} {r[16]}\n')
    txt.append('## KS (observable rate class: D [95 % seed bootstrap], median D of one seed, p_seed, null median/95, D between arrangements min/med/max)')
    for r in ks_rows:
        txt.append(f'{r[0]:2s} {r[1]:.9f} {r[2]:8s} D={r[3]:.4f} [{r[4]:.4f},{r[5]:.4f}] Dseed_med={r[6]:.4f} p_seed={r[9]:.4f} null={r[10]:.4f}/{r[11]:.4f} Darr={r[12]:.4f}/{r[13]:.4f}/{r[14]:.4f}')
    (out / 'ex_tri_moments.txt').write_text('\n'.join(prov + txt) + '\n')
    print('\n'.join(txt))


if __name__ == '__main__':
    main()
