#!/usr/bin/env python3
"""Stealthy chi = 0.3 against matched fluid, by feed rate (descriptive).

    ex_tests.py [--outdir data/ex] [--nperm 20000]

Unit = arrangement (10 stealthy + 10 fluid; the 5 seeds of each pooled first). The p value comes from permuting the class
label between the 20 arrangements; the same permutations are used for every rate and observable (so the min-p over rates is
a Westfall-Young adjustment of "some rate differs").

Grain-level statistics (pooled grains that exit, a grain counts once, as in scripts/ks/ks_exit.py):
  KS   exact two-sample KS distance D of dx (relative to injection_x), of dx_own (from the grain's own injection point; a
       sensitivity check) and of t_exit;
  chi2 Pearson homogeneity of the histograms: dx in 1-unit bins -90..90 (+2 overflow bins, the binning of S1), t_exit in
       0.02-wide bins of log10 t from 1.6 to 4.4 (+2 overflow); adjacent bins merged left to right until every merged bin of
       the pooled (stealthy + fluid) histogram has >= 20 grains. The merging is fixed before any permutation.
  p = (1 + #{perm >= obs}) / (1 + nperm), nperm random permutations (seed 20261210); MC SE sqrt(p(1-p)/nperm).
Arrangement-level statistics (one number per arrangement; |Welch t| of the difference of class means): mean dx, ln sd dx,
  transmission, mean ln t, sd ln t. All C(20,10) = 184756 assignments are enumerated: the p is EXACT (no MC error).
Holm: over the three rates, within each statistic. min-p: Westfall-Young over the three rates, same permutations.
Reference scale: (i) the null of the statistic (median, 95th and 99th percentile of the permutations); (ii) the statistic
between two halves (5 + 5 arrangements) of ONE class, all C(10,5) = 252 splits enumerated; for D the halves are scaled by
1/sqrt(2) (each half has half the arrangements, so D is ~sqrt(2) larger than at full size; the factor is exact for equal
group sizes only to leading order and is checked here against the ratio median(halves)/median(null)); chi2 needs no
scaling. Output: ex_tests.txt, ex_tests.tsv, ex_tests_null.npz, and the data of the figures
(ex_dx_ecdf.tsv, ex_dx_density.tsv, ex_t_ecdf.tsv, ex_t_density.tsv).
"""
import argparse
import itertools
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hgpaths import DATA  # noqa: E402
import ex_common as C  # noqa: E402
import ex_load as L  # noqa: E402
import fastks  # noqa: E402
import permks  # noqa: E402

NHALF_SPLITS = 252
GRID_DX = np.arange(-60.0, 60.01, 0.5)
GRID_LT = np.arange(1.7, 3.6001, 0.01)       # log10 t grid of the ECDF-difference figure (t = 50 ... 4000)


def pvals(obs, perm, tol=1e-9):
    """perm: (nperm, k) statistics of the permutations; obs (k,). Convention: the observed value counts as one permutation."""
    return (1 + (perm >= obs - tol).sum(axis=0)) / (1 + len(perm))


def minp_adjust(obs, perm, tol=1e-9):
    """p per column and the Westfall-Young min-p over the columns (same convention for every permutation draw)."""
    pobs = pvals(obs, perm, tol)
    pp = np.empty_like(perm)
    for j in range(perm.shape[1]):
        srt = np.sort(perm[:, j])
        pp[:, j] = (len(perm) - np.searchsorted(srt, perm[:, j], side='left')) / (1 + len(perm))
    return pobs, (1 + np.sum(pp.min(axis=1) <= pobs.min() + 1e-12)) / (1 + len(perm))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--outdir', default=str(DATA / 'ex'))
    ap.add_argument('--nperm', type=int, default=20000)
    args = ap.parse_args()
    out = Path(args.outdir)
    NP = args.nperm
    D = L.add_state(L.load_ex())
    G = C.grouped(D, state=True)
    n_arr = 20
    label = np.arange(n_arr) >= 10                  # True = fluid; arrangement index i < 10 stealthy, >= 10 fluid
    rng = np.random.default_rng(20261210)
    LABS = np.array([rng.permutation(label) for _ in range(NP)])
    lines = ['# ex_tests.py: stealthy chi=0.3 vs matched fluid by feed rate (descriptive)']
    lines += L.provenance([__file__, C.__file__, L.__file__, HERE / 'fastks.py', Path(permks.__file__)])
    lines += L.input_provenance(D)
    lines.append(f'# permutations: {NP} random (seed 20261210; the same label permutations for every rate and observable); arrangement-level statistics: exact enumeration of 184756 assignments')
    lines.append(f'# MC standard error of a random-permutation p: sqrt(p(1-p)/{NP}) (0.0019 at p=0.07, 0.0031 at p=0.25, 0.0035 at p=0.5); exact p have none')
    lines.append('# class label: arrangement index 0-9 stealthy, 10-19 fluid; D = KS distance; "halves" = between two halves (5+5 arrangements) of one class, all 252 splits')

    def stack(rate, key):
        arrs = [G[('stealthy', rate)][key][i] for i in range(10)] + [G[('fluid', rate)][key][i] for i in range(10)]
        return arrs

    tsv = []
    npz = {'rates': np.array(C.RATES)}
    A_all = C.all_assignments()
    half_assign = np.array([np.isin(np.arange(10), c) for c in itertools.combinations(range(10), 5)])   # (252, 10)
    results_ks = {}
    # ------------------------------------------------------------- grain-level tests
    obs_specs = [('dx', 'dx', None), ('dx_own', 'dx_own', None), ('t', 't', None)]
    store = {}
    for rate in C.RATES:
        for obs in ('dx', 'dx_own', 't'):
            if obs == 'dx_own':
                # displacement from the grain's own injection point (kept as sensitivity)
                arrs = []
                for cls in C.CLASSES:
                    for a in range(10):
                        rr = [r for r in D['runs'] if r['cls'] == cls and r['rate'] == rate and r['arr'] == a]
                        arrs.append(np.concatenate([r['dx'][~r['trapped']] for r in rr]))
            else:
                arrs = stack(rate, obs)
            vals = np.concatenate(arrs)
            arr = np.concatenate([np.full(len(x), i) for i, x in enumerate(arrs)])
            cum, npa = fastks.cum_matrix(vals, arr, n_arr)
            d_obs = fastks.ks_labels(cum, npa, label)[0]
            d_perm = fastks.ks_labels(cum, npa, LABS)
            # control: the observed D against permks.KS (own exact implementation of the earlier stage)
            assert abs(d_obs - permks.KS(vals, arr, n_arr).stat(label)) < 1e-12
            # halves of one class
            hd = {}
            for cls_i, cls in enumerate(C.CLASSES):
                sel = np.arange(10) + 10 * cls_i
                hd[cls] = fastks.ks_labels(cum[:, sel], npa[sel], half_assign)
            store[(rate, obs)] = dict(d_obs=d_obs, d_perm=d_perm, halves=hd, cum=cum, npa=npa, vals=vals, arr=arr)
            if obs in ('dx', 't'):
                if obs == 'dx':
                    cnt = np.array([C.counts_with_overflow(x, C.DX_EDGES) for x in arrs])
                else:
                    cnt = np.array([C.counts_with_overflow(np.log10(x), C.LT_EDGES) for x in arrs])
                grp = C.merge_bins(cnt.sum(axis=0), C.MIN_POOLED)
                cm = np.stack([np.bincount(grp, weights=cnt[i], minlength=grp.max() + 1) for i in range(n_arr)])
                x_obs = fastks.chi2_labels(cm, label)[0]
                assert abs(x_obs - permks.chi2_stat(cm, label)) < 1e-8
                x_perm = fastks.chi2_labels(cm, LABS)
                hx = {}
                for cls_i, cls in enumerate(C.CLASSES):
                    sel = np.arange(10) + 10 * cls_i
                    hx[cls] = fastks.chi2_labels(cm[sel], half_assign)
                store[(rate, obs)].update(x_obs=x_obs, x_perm=x_perm, x_halves=hx, nbins=int(grp.max() + 1))
    # ------------------------------------------------------------- report grain-level
    for obs, title in (('dx', 'dx (lateral position at exit relative to injection_x, unwrapped)'),
                       ('dx_own', 'dx_own (displacement from the grain\'s own injection point; sensitivity check)'),
                       ('t', 't_exit (time from injection to exit)')):
        D_obs = np.array([store[(r, obs)]['d_obs'] for r in C.RATES])
        D_perm = np.stack([store[(r, obs)]['d_perm'] for r in C.RATES], axis=1)
        pD, minD = minp_adjust(D_obs, D_perm)
        hD = C.holm(pD)
        lines.append(f'## KS of {title}; pooled grains, permutation of the class label between arrangements')
        lines.append('columns: rate | grains stealthy fluid | D | p +- MC SE | Holm (3 rates) | null D: median, 95th, 99th pct | '
                     'halves of one class, D/sqrt2: median, 95th pct, share >= D_obs (stealthy halves; fluid halves) | median(halves)/median(null)')
        for j, rate in enumerate(C.RATES):
            st = store[(rate, obs)]
            ns = int(st['npa'][:10].sum())
            nf = int(st['npa'][10:].sum())
            hs = {c: v / np.sqrt(2) for c, v in st['halves'].items()}
            ratio = {c: float(np.median(v) / np.median(st['d_perm'])) for c, v in st['halves'].items()}
            lines.append(f"{rate:.9f} | {ns} {nf} | D={st['d_obs']:.5f} | p={pD[j]:.4f}+-{permks.mc_se(pD[j], NP):.4f} | holm={hD[j]:.4f} | null "
                         f"{np.median(st['d_perm']):.5f} {np.quantile(st['d_perm'], 0.95):.5f} {np.quantile(st['d_perm'], 0.99):.5f} | halves/sqrt2 "
                         f"S: {np.median(hs['stealthy']):.5f} {np.quantile(hs['stealthy'], 0.95):.5f} {np.mean(hs['stealthy'] >= st['d_obs']):.3f}; "
                         f"F: {np.median(hs['fluid']):.5f} {np.quantile(hs['fluid'], 0.95):.5f} {np.mean(hs['fluid'] >= st['d_obs']):.3f} | ratio {ratio['stealthy']:.2f} {ratio['fluid']:.2f}")
            tsv.append(('KS_' + obs, rate, st['d_obs'], pD[j], permks.mc_se(pD[j], NP), hD[j], minD, np.median(st['d_perm']),
                        np.quantile(st['d_perm'], 0.95), np.median(np.concatenate(list(hs.values()))), np.quantile(np.concatenate(list(hs.values())), 0.95),
                        np.mean(np.concatenate(list(hs.values())) >= st['d_obs'])))
        lines.append(f'some rate differs (min-p over the three rates, same permutations): p = {minD:.4f}')
        npz[f'D_obs_{obs}'] = D_obs
        npz[f'D_perm_{obs}'] = D_perm
        for rate in C.RATES:
            for c, v in store[(rate, obs)]['halves'].items():
                npz[f'halves_D_{obs}_{c}_{C.RATE_TAG[rate]}'] = v
        if obs in ('dx', 't'):
            X_obs = np.array([store[(r, obs)]['x_obs'] for r in C.RATES])
            X_perm = np.stack([store[(r, obs)]['x_perm'] for r in C.RATES], axis=1)
            pX, minX = minp_adjust(X_obs, X_perm)
            hX = C.holm(pX)
            lines.append(f'## chi-square of homogeneity of the histograms of {obs} (bins merged to >= 20 pooled grains), same permutations')
            lines.append('columns: rate | bins | chi2 | p +- MC SE | Holm | null chi2: median, 95th pct (asymptotic: bins-1 dof) | halves of one class: median, 95th pct, share >= chi2_obs (stealthy; fluid)')
            for j, rate in enumerate(C.RATES):
                st = store[(rate, obs)]
                hxs, hxf = st['x_halves']['stealthy'], st['x_halves']['fluid']
                lines.append(f"{rate:.9f} | {st['nbins']} | chi2={st['x_obs']:.2f} | p={pX[j]:.4f}+-{permks.mc_se(pX[j], NP):.4f} | holm={hX[j]:.4f} | null "
                             f"{np.median(st['x_perm']):.2f} {np.quantile(st['x_perm'], 0.95):.2f} (dof {st['nbins'] - 1}) | halves S: {np.median(hxs):.2f} {np.quantile(hxs, 0.95):.2f} "
                             f"{np.mean(hxs >= st['x_obs']):.3f}; F: {np.median(hxf):.2f} {np.quantile(hxf, 0.95):.2f} {np.mean(hxf >= st['x_obs']):.3f}")
                tsv.append(('chi2_' + obs, rate, st['x_obs'], pX[j], permks.mc_se(pX[j], NP), hX[j], minX, np.median(st['x_perm']), np.quantile(st['x_perm'], 0.95),
                            np.median(np.concatenate([hxs, hxf])), np.quantile(np.concatenate([hxs, hxf]), 0.95), np.mean(np.concatenate([hxs, hxf]) >= st['x_obs'])))
            lines.append(f'some rate differs (min-p): p = {minX:.4f}')
            npz[f'X_obs_{obs}'] = X_obs
            npz[f'X_perm_{obs}'] = X_perm
    # ------------------------------------------------------------- arrangement-level, exact
    lines.append('## arrangement-level statistics (one value per arrangement, 5 seeds pooled); |Welch t| of the class difference; EXACT permutation p over the 184756 assignments')
    lines.append('columns: statistic rate | mean stealthy | mean fluid | fluid - stealthy +- Welch SE | |t| | p exact | Holm (3 rates) | ratio-type effect')
    for name in C.ARR_STATS:
        T_obs, T_all, vals_by_rate = [], [], []
        for rate in C.RATES:
            v = np.concatenate([C.arr_stat(G[('stealthy', rate)], name), C.arr_stat(G[('fluid', rate)], name)])
            vals_by_rate.append(v)
            T_obs.append(C.welch_t(v[10:], v[:10]))
            T_all.append(C.welch_t_assign(v, A_all))
        T_obs = np.array(T_obs)
        T_all = np.stack(T_all, axis=1)
        pobs = (T_all >= T_obs - 1e-9).mean(axis=0)
        # Westfall-Young min-p over rates, exact
        pp = np.empty_like(T_all)
        for j in range(3):
            srt = np.sort(T_all[:, j])
            pp[:, j] = (len(T_all) - np.searchsorted(srt, T_all[:, j], side='left')) / len(T_all)
        minp = np.mean(pp.min(axis=1) <= pobs.min() + 1e-12)
        h = C.holm(pobs)
        for j, rate in enumerate(C.RATES):
            v = vals_by_rate[j]
            s, f = v[:10], v[10:]
            se = np.sqrt(s.var(ddof=1) / 10 + f.var(ddof=1) / 10)
            eff = f'sd ratio F/S = {np.exp(f.mean() - s.mean()):.4f}' if name in ('logsd_dx',) else ''
            lines.append(f'{name} {rate:.9f} | {s.mean():.5g} | {f.mean():.5g} | {f.mean() - s.mean():+.4g} +- {se:.3g} | |t|={T_obs[j]:.3f} | p={pobs[j]:.4f} | holm={h[j]:.4f} | {eff}')
            tsv.append(('arr_' + name, rate, T_obs[j], pobs[j], 0.0, h[j], minp, float(np.median(T_all[:, j])), float(np.quantile(T_all[:, j], 0.95)),
                        f.mean() - s.mean(), se, np.nan))
        lines.append(f'{name}: some rate differs (min-p over the three rates, exact): p = {minp:.4f}')
    # ------------------------------------------------------------- figure data: ECDF differences with the permutation band, densities
    for obs, grid, tag in (('dx', GRID_DX, 'dx'), ('t', GRID_LT, 't')):
        with open(out / f'ex_{tag}_ecdf.tsv', 'w') as f:
            for l in lines[1:7]:
                if l.startswith('# provenance') or l.startswith('# input'):
                    f.write(l + '\n')
            f.write(f"# ECDF of the pooled grains that exit (Fs stealthy, Ff fluid) and F_stealthy - F_fluid, by feed rate; grid {'dx in units of d' if obs == 'dx' else 'log10(t_exit), t in reduced time'}; "
                    f"lo/hi = 2.5th/97.5th percentile of the same difference over {NP} random class labellings of the 20 arrangements (permutation null); ex_tests.py\n")
            f.write('# columns: x ' + ' '.join(f'Fs_{C.RATE_TAG[r]} Ff_{C.RATE_TAG[r]} diff_{C.RATE_TAG[r]} lo_{C.RATE_TAG[r]} hi_{C.RATE_TAG[r]}' for r in C.RATES) + '\n')
            cols = []
            for rate in C.RATES:
                arrs = stack(rate, obs)
                xs = [a if obs == 'dx' else np.log10(a) for a in arrs]
                cnt = np.array([np.searchsorted(np.sort(x), grid, side='right') for x in xs], float)
                npa = np.array([len(x) for x in xs], float)
                d_obs = fastks.ecdf_diff_labels(cnt, npa, label)[0]
                d_per = fastks.ecdf_diff_labels(cnt, npa, LABS)
                fs = cnt[:10].sum(axis=0) / npa[:10].sum()
                ff = cnt[10:].sum(axis=0) / npa[10:].sum()
                assert np.allclose(fs - ff, d_obs)
                cols += [fs, ff, d_obs, np.quantile(d_per, 0.025, axis=0), np.quantile(d_per, 0.975, axis=0)]
            for k, g in enumerate(grid):
                f.write(f'{g:.4f} ' + ' '.join(f'{c[k]:.6f}' for c in cols) + '\n')
    # density: per-class histogram of dx (bin 2 d) and of log10 t (bin 0.05), mean over arrangements of the per-arrangement
    # normalised histogram, SE = sd/sqrt(10) over arrangements
    for obs, edges, tag in (('dx', np.arange(-60, 60.01, 2.0), 'dx'), ('t', np.arange(1.6, 4.0001, 0.05), 't')):
        with open(out / f'ex_{tag}_density.tsv', 'w') as f:
            for l in lines[1:7]:
                if l.startswith('# provenance') or l.startswith('# input'):
                    f.write(l + '\n')
            f.write(f"# density (per unit {'dx' if obs == 'dx' else 'log10 t'}) of the grains that exit: mean over the 10 arrangements of each class of the per-arrangement "
                    f"histogram (normalised to the grains of that arrangement inside the range and out of range, i.e. to all exited grains), SE = sd/sqrt(10); ex_tests.py\n")
            f.write('# columns: x_centre then, for each rate and class, mean and se\n')
            f.write('# order: ' + ' '.join(f'{C.RATE_TAG[r]}_{c}_mean {C.RATE_TAG[r]}_{c}_se' for r in C.RATES for c in C.CLASSES) + '\n')
            cen = 0.5 * (edges[1:] + edges[:-1])
            cols = []
            w = edges[1] - edges[0]
            for rate in C.RATES:
                for cls in C.CLASSES:
                    arrs = G[(cls, rate)]['dx' if obs == 'dx' else 't']
                    H = np.array([np.histogram(a if obs == 'dx' else np.log10(a), edges)[0] / (len(a) * w) for a in arrs])
                    cols += [H.mean(axis=0), H.std(axis=0, ddof=1) / np.sqrt(10)]
            for k, cc in enumerate(cen):
                f.write(f'{cc:.4f} ' + ' '.join(f'{c[k]:.6g}' for c in cols) + '\n')
    with open(out / 'ex_tests.tsv', 'w') as f:
        for l in lines:
            if l.startswith('# provenance') or l.startswith('# input'):
                f.write(l + '\n')
        f.write('# columns: test feed_rate statistic p p_se_mc p_holm_3rates p_minp_3rates null_median null_95th halves_median halves_95th halves_share_ge_obs\n')
        f.write('# for arr_* tests: statistic = |Welch t|, p exact (p_se_mc = 0), halves_median = fluid - stealthy difference, halves_95th = its Welch SE, last column empty\n')
        for r in tsv:
            f.write(f'{r[0]} {r[1]:.9f} ' + ' '.join('nan' if (isinstance(x, float) and np.isnan(x)) else f'{x:.6g}' for x in r[2:]) + '\n')
    np.savez(out / 'ex_tests_null.npz', **npz)
    (out / 'ex_tests.txt').write_text('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
