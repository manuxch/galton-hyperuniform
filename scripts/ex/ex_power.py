#!/usr/bin/env python3
"""Simulated power of the stealthy-vs-fluid tests of EX to a known alteration of one group (calibration, not a test;
descriptive).

    ex_power.py [--outdir data/ex] [--procs 12]

Design (on the real data, one feed rate at a time): the 20 arrangements are split at random into two groups of 10, with 5
stealthy + 5 fluid in each (so the real class difference, if any, cancels in expectation); the grains of group B are altered by a
KNOWN amount and the two groups are compared with the same statistic as the real test. A simulation 'rejects' when the statistic
exceeds the 95th percentile of its permutation null (the null of the real 10 vs 10 comparison: ex_tests_null.npz for KS and
chi-square, the exact enumeration of the 184756 assignments for the arrangement-level |Welch t|). Power(delta) = share of
simulations that reject. Alterations: 'width' dx -> (1 + delta) dx (spread change at fixed centre = injection_x), 'shift'
dx -> dx + s (s in units of d), 'tscale' t_exit -> (1 + delta) t_exit. Statistics: KS of the pooled grains, chi-square of the
histograms (bins fixed from the unaltered pooled data), and the arrangement-level test that targets the alteration (ln sd dx for
width, mean dx for shift, mean ln t_exit for tscale).
The 50 % power point is DEFINED as the alteration at which this share is 0.5, and it is found by simulation in three stages:
(1) a coarse grid (150 simulations per point) locates the crossing; (2) five points within +-30 % of it (300 simulations
each) are fitted by a straight line; (3) a run of 800 simulations at that line-fit value is pooled with stage 2 in a maximum-
likelihood probit fit power = Phi((delta - delta_50)/sigma), which gives the reported delta_50; (4) an INDEPENDENT verification run
at that delta_50 (1000 simulations, new seeds) whose power (+- binomial SE) is reported, so that the value is not an
interpolation on a coarse grid. The size
(share of rejections at delta = 0, 1000 simulations) is reported too: it should be ~0.05.
Seeds: fixed; every task has its own stream (SeedSequence), so the result does not depend on the scheduling.
"""
import argparse
import multiprocessing as mp
import os
import sys
from pathlib import Path

os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hgpaths import DATA  # noqa: E402
import ex_common as C  # noqa: E402
import ex_load as L  # noqa: E402
import permks  # noqa: E402

TARGET = {'width': 'logsd_dx', 'shift': 'mean_dx', 'tscale': 'mean_logt'}
OBS = {'width': 'dx', 'shift': 'dx', 'tscale': 't'}
GRID1 = {'width': [0, 0.01, 0.02, 0.03, 0.05, 0.08, 0.12, 0.18, 0.25],
         'shift': [0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0],
         'tscale': [0, 0.01, 0.02, 0.04, 0.07, 0.10, 0.15, 0.25]}
STATS = ['ks', 'chi2', 'arr']
W = {}          # per-process data, filled before the pool is created


def prepare(D):
    G = C.grouped(D)
    null = np.load(DATA / 'ex' / 'ex_tests_null.npz')   # written by ex_tests.py
    A_all = C.all_assignments()
    for ri, rate in enumerate(C.RATES):
        for obs in ('dx', 't'):
            arrs = [G[('stealthy', rate)][obs][i] for i in range(10)] + [G[('fluid', rate)][obs][i] for i in range(10)]
            edges = C.DX_EDGES if obs == 'dx' else C.LT_EDGES
            tr = (lambda x: x) if obs == 'dx' else np.log10
            cnt = np.array([C.counts_with_overflow(tr(x), edges) for x in arrs])
            grp = C.merge_bins(cnt.sum(axis=0), C.MIN_POOLED)
            W[(ri, obs)] = dict(arrs=arrs, grp=grp, nb=int(grp.max() + 1), edges=edges, tr=tr,
                                q_ks=float(np.quantile(null[f'D_perm_{obs}'][:, ri], 0.95)),
                                q_chi2=float(np.quantile(null[f'X_perm_{obs}'][:, ri], 0.95)))
    # exact 95th percentile of the arrangement-level |Welch t| (184756 assignments)
    for ri, rate in enumerate(C.RATES):
        for alt, name in TARGET.items():
            v = np.concatenate([C.arr_stat(G[('stealthy', rate)], name), C.arr_stat(G[('fluid', rate)], name)])
            W[(ri, 'q_arr', alt)] = float(np.quantile(C.welch_t_assign(v, A_all), 0.95))


def alter(x, kind, amount):
    if kind == 'width':
        return x * (1.0 + amount)
    if kind == 'shift':
        return x + amount
    return x * (1.0 + amount)


def one_task(task):
    ri, alt, amount, nsim, stats_, tid = task
    obs = OBS[alt]
    d = W[(ri, obs)]
    arrs = d['arrs']
    rng = np.random.default_rng(np.random.SeedSequence([20261211, tid]))
    n_arr = 20
    hit = {s: 0 for s in stats_}
    for _ in range(nsim):
        lab = np.zeros(n_arr, bool)
        lab[rng.permutation(10)[:5]] = True
        lab[10 + rng.permutation(10)[:5]] = True
        xs = [alter(arrs[i], alt, amount) if lab[i] else arrs[i] for i in range(n_arr)]
        if 'ks' in stats_:
            vals = np.concatenate(xs)
            arr = np.concatenate([np.full(len(x), i) for i, x in enumerate(xs)])
            hit['ks'] += permks.KS(vals, arr, n_arr).stat(lab) > d['q_ks']
        if 'chi2' in stats_:
            cnt = np.array([C.counts_with_overflow(d['tr'](x), d['edges']) for x in xs])
            cm = np.stack([np.bincount(d['grp'], weights=cnt[i], minlength=d['nb']) for i in range(n_arr)])
            hit['chi2'] += permks.chi2_stat(cm, lab) > d['q_chi2']
        if 'arr' in stats_:
            name = TARGET[alt]
            if name == 'logsd_dx':
                v = np.array([np.log(x.std(ddof=1)) for x in xs])
            elif name == 'mean_dx':
                v = np.array([x.mean() for x in xs])
            else:
                v = np.array([np.log(x).mean() for x in xs])
            hit['arr'] += C.welch_t(v[lab], v[~lab]) > W[(ri, 'q_arr', alt)]
    return {s: hit[s] / nsim for s in stats_}


def probit_d50(pts):
    """Maximum-likelihood probit fit power(delta) = Phi((delta - d50) / sigma) of the points (delta, hits, n); returns d50."""
    from scipy.optimize import minimize
    from scipy.stats import norm
    g = np.array([p[0] for p in pts])
    h = np.array([p[1] for p in pts])
    n = np.array([p[2] for p in pts], float)

    def nll(th):
        pr = np.clip(norm.cdf((g - th[0]) / np.exp(th[1])), 1e-9, 1 - 1e-9)
        return -np.sum(h * np.log(pr) + (n - h) * np.log(1 - pr))
    g0 = float(np.mean(g))
    r = minimize(nll, [g0, np.log(0.3 * g0)], method='Nelder-Mead', options={'xatol': 1e-6, 'fatol': 1e-9, 'maxiter': 2000})
    return float(r.x[0]) if r.success else None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--outdir', default=str(DATA / 'ex'))
    ap.add_argument('--procs', type=int, default=12)
    ap.add_argument('--n1', type=int, default=150)
    ap.add_argument('--n2', type=int, default=300)
    ap.add_argument('--n3', type=int, default=800)
    ap.add_argument('--n4', type=int, default=1000)
    args = ap.parse_args()
    out = Path(args.outdir)
    D = L.load_ex()
    prepare(D)
    lines = ['# ex_power.py: simulated power of the stealthy-vs-fluid tests to a known alteration of one group (calibration)']
    lines += L.provenance([__file__, C.__file__, L.__file__, out / 'ex_tests_null.npz', Path(permks.__file__)])
    lines += L.input_provenance(D)
    lines.append(f'# stages: 1) grid, {args.n1} simulations per point; 2) five points within +-30% of the crossing, {args.n2} each, straight-line fit; 3) {args.n3} simulations at the line-fit value, pooled with stage 2 in a probit fit (delta_50); 4) independent verification at delta_50, {args.n4} simulations; size: 1000 simulations at delta = 0')
    lines.append('# the 20 arrangements are split at random (5 stealthy + 5 fluid per group); rejection = statistic above the 95th percentile of the permutation null of the real comparison')
    tid = [0]

    def run(pool, jobs):
        res = pool.map(one_task, [(ri, alt, amt, n, st, tid[0] + k) for k, (ri, alt, amt, n, st) in enumerate(jobs)])
        tid[0] += len(jobs)
        return res
    results = []
    with mp.get_context('fork').Pool(args.procs) as pool:
        # size
        jobs = [(ri, alt, 0.0, 1000, STATS) for ri in range(3) for alt in TARGET]
        size = run(pool, jobs)
        # stage 1
        jobs1 = [(ri, alt, g, args.n1, STATS) for ri in range(3) for alt in TARGET for g in GRID1[alt]]
        res1 = run(pool, jobs1)
        curve1 = {}
        for (ri, alt, g, n, st), r in zip(jobs1, res1):
            curve1.setdefault((ri, alt), []).append((g, r))
        est = {}
        for (ri, alt), pts in curve1.items():
            gs = np.array([p[0] for p in pts], float)
            for s in STATS:
                pw = np.array([p[1][s] for p in pts])
                # first crossing of 0.5 (power is increasing up to noise)
                k = np.nonzero(pw >= 0.5)[0]
                if len(k) == 0 or k[0] == 0:
                    est[(ri, alt, s)] = None
                else:
                    k = k[0]
                    est[(ri, alt, s)] = float(np.interp(0.5, [pw[k - 1], pw[k]], [gs[k - 1], gs[k]]))
        # stage 2
        jobs2, keys2 = [], []
        for key, e in est.items():
            if e is None:
                continue
            for f in (0.7, 0.85, 1.0, 1.15, 1.3):
                jobs2.append((key[0], key[1], e * f, args.n2, [key[2]]))
                keys2.append(key)
        res2 = run(pool, jobs2)
        fit = {}
        for key, job, r in zip(keys2, jobs2, res2):
            fit.setdefault(key, []).append((job[2], r[key[2]]))
        d50 = {}
        for key, pts in fit.items():
            g = np.array([p[0] for p in pts])
            pw = np.array([p[1] for p in pts])
            slope, icpt = np.polyfit(g, pw, 1)
            d50[key] = float((0.5 - icpt) / slope) if slope > 0 else None
        # stage 3: verification at the line-fit crossing; pooled with stage 2 in a probit fit
        jobs3, keys3 = [], []
        for key, v in d50.items():
            if v is not None and v > 0:
                jobs3.append((key[0], key[1], v, args.n3, [key[2]]))
                keys3.append(key)
        res3 = run(pool, jobs3)
        ver3 = {k: (j[2], r[k[2]]) for k, j, r in zip(keys3, jobs3, res3)}
        final = {}
        for key in ver3:
            pts = [(g, p * args.n2, args.n2) for g, p in fit[key]] + [(ver3[key][0], ver3[key][1] * args.n3, args.n3)]
            final[key] = probit_d50(pts)
        # stage 4: independent verification at the probit delta_50
        jobs4, keys4 = [], []
        for key, v in final.items():
            if v is not None and v > 0:
                jobs4.append((key[0], key[1], v, args.n4, [key[2]]))
                keys4.append(key)
        res4 = run(pool, jobs4)
        ver = {k: (j[2], r[k[2]]) for k, j, r in zip(keys4, jobs4, res4)}
    lines.append('## size (share of rejections at delta = 0; 1000 simulations; MC SE 0.007): rate | alteration(obs) | KS chi2 arrangement-level')
    for (ri, alt, _, _, _), r in zip(jobs, size):
        lines.append(f"{C.RATES[ri]:.9f} | {alt} ({OBS[alt]}) | " + ' '.join(f'{s}={r[s]:.3f}' for s in STATS))
    lines.append('## stage 1 power curves (150 simulations per point; MC SE <= 0.04)')
    for (ri, alt), pts in curve1.items():
        for s in STATS:
            lines.append(f"{C.RATES[ri]:.9f} {alt} {s}: " + ' '.join(f'{g:g}:{r[s]:.2f}' for g, r in pts))
    lines.append('## delta_50 (alteration giving 50 % power), verification power at that point')
    lines.append('columns: rate | alteration | statistic | crossing of the coarse grid | delta_50 (probit fit of stages 2+3) | power at delta_50 (independent run, 1000 sims) +- SE | stage-2 points (delta:power)')
    tsv = []
    for ri in range(3):
        for alt in TARGET:
            for s in STATS:
                key = (ri, alt, s)
                e = est.get(key)
                if key in ver:
                    d, pw = ver[key]
                    se = np.sqrt(pw * (1 - pw) / args.n4)
                    pts = ' '.join(f'{g:.4g}:{p:.2f}' for g, p in sorted(fit[key]))
                    lines.append(f"{C.RATES[ri]:.9f} | {alt} | {s} | {e:.4g} | {d:.4g} | {pw:.3f} +- {se:.3f} | {pts}")
                    tsv.append((C.RATES[ri], alt, s, e, d, pw, se))
                else:
                    lines.append(f"{C.RATES[ri]:.9f} | {alt} | {s} | not reached on the grid (max {GRID1[alt][-1]:g}) or at the first point | - | - |")
                    tsv.append((C.RATES[ri], alt, s, np.nan, np.nan, np.nan, np.nan))
    with open(out / 'ex_power.tsv', 'w') as f:
        for l in lines:
            if l.startswith('# provenance') or l.startswith('# input'):
                f.write(l + '\n')
        f.write('# columns: feed_rate alteration statistic crossing_coarse delta50 power_at_delta50 power_se   (width, tscale: relative change; shift: units of d)\n')
        for r in tsv:
            f.write(f'{r[0]:.9f} {r[1]} {r[2]} ' + ' '.join(f'{x:.5g}' for x in r[3:]) + '\n')
    # curves for the figure: stage-1 grid + stage-2 points
    with open(out / 'ex_power_curves.tsv', 'w') as f:
        f.write('# columns: feed_rate alteration statistic delta power n_sims   (stage 1: 150, stage 2: 300 simulations per point); ex_power.py\n')
        for (ri, alt), pts in curve1.items():
            for s in STATS:
                for g, r in pts:
                    f.write(f'{C.RATES[ri]:.9f} {alt} {s} {g:.5g} {r[s]:.4f} {args.n1}\n')
        for key, pts in fit.items():
            for g, p in pts:
                f.write(f'{C.RATES[key[0]]:.9f} {key[1]} {key[2]} {g:.5g} {p:.4f} {args.n2}\n')
    (out / 'ex_power.txt').write_text('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
