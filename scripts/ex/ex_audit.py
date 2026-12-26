#!/usr/bin/env python3
"""Controls of the EX comparison (descriptive): observation window, non-stationary trapping,
confidence intervals of the class effects, steady-state sensitivity. No simulation; reads runs/ex (read-only).

    ex_audit.py [--outdir data/ex] [--nperm 20000]

A. Common observation window. Every run lasts until the 2000 grains are fed and at rest, so its duration is
   t_end ~ 2000/(rate Lx) + 110: 20100, 6800, 2100 for the three rates. A grain that would still be held when the run ends is
   counted as trapped, so the tail of t_exit and the transmission depend on the window. To compare at equal window, the low and
   middle rates are censored with the window of the high rate: grain `id` is injected at id/(rate Lx) and the high-rate run
   lasts T_high (mean t_end of its 100 runs), so the window is W(id) = T_high - id/(rate_high Lx); a grain counts as exited only
   if it exited and t_exit <= W(id). This is CENSORING OF THE LOW-RATE DATA, not a simulation of the low rate with the short
   window (the dynamics would be the same only if the grains were released by time and not by the arrival of later grains).
   The high rate is the measured one. Both numbers are reported (own window / common window).
B. Non-stationary trapping: share of trapped grains in the first 200, the central 1600 and the last 200 grains
   injected (by id); sensitivity analysis: the class comparisons repeated on the central grains only (id 200-1799).
C. Welch 95 % confidence intervals of the class effects per arrangement: ratio of the sd of dx (exp of the interval of the
   difference of ln sd), difference of the means of dx, of the transmission and of the t_exit statistics (fluid - stealthy).
D. Other controls: tail share of the ECDF beyond log10 t = 3.6; grains inside the board from the simulator logs;
   tail check P(300 < t < 1100) among grains of id >= 200 whose own window is >= 1200 (see below).
Permutation p values as in ex_tests.py (arrangement = unit; 20000 random label permutations seed 20261210 for KS and chi-square,
exact enumeration of the 184756 assignments for the arrangement-level statistics).
"""
import argparse
import re
import sys
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hgpaths import DATA, RUNS  # noqa: E402
import ex_common as C  # noqa: E402
import ex_load as L  # noqa: E402
import ex_tests as T  # noqa: E402
import fastks  # noqa: E402
import permks  # noqa: E402

R_HIGH = L.RATES[2]


def group(D, rate_cls_sel, sel=None, exit_ok=None):
    """Like ex_common.grouped but with a mask of the grains considered (sel(run) -> bool rows) and a rule of what counts as exited."""
    G = {}
    for cls in C.CLASSES:
        for rate in C.RATES:
            g = dict(dx=[], t=[], n_total=np.zeros(C.NARR, int), n_exit=np.zeros(C.NARR, int), n_pile=np.zeros(C.NARR, int), dx_trap=[])
            for a in range(C.NARR):
                rr = [r for r in D['runs'] if r['cls'] == cls and r['rate'] == rate and r['arr'] == a]
                dx, t, nt, ne = [], [], 0, 0
                for r in rr:
                    s = np.ones(len(r['id']), bool) if sel is None else sel(r)
                    ok = ~r['trapped'] if exit_ok is None else exit_ok(r)
                    e = s & ok
                    dx.append(r['dx_inj'][e])
                    t.append(r['t_exit'][e])
                    nt += int(s.sum())
                    ne += int(e.sum())
                g['dx'].append(np.concatenate(dx))
                g['t'].append(np.concatenate(t))
                g['n_total'][a], g['n_exit'][a] = nt, ne
            G[(cls, rate)] = g
    return G


def welch_ci(x, y, level=0.95):
    """Welch interval of mean(y) - mean(x)."""
    vx, vy = x.var(ddof=1) / len(x), y.var(ddof=1) / len(y)
    se = np.sqrt(vx + vy)
    df = (vx + vy) ** 2 / (vx ** 2 / (len(x) - 1) + vy ** 2 / (len(y) - 1))
    q = stats.t.ppf(0.5 + level / 2, df)
    d = y.mean() - x.mean()
    return d, se, d - q * se, d + q * se, df


def exact_p(v, A_all):
    """exact permutation p of the |Welch t| of the 20 values v (first 10 stealthy, last 10 fluid)."""
    t_obs = C.welch_t(v[10:], v[:10])
    return float(np.mean(C.welch_t_assign(v, A_all) >= t_obs - 1e-9))


def vec(G, rate, name):
    return np.concatenate([C.arr_stat(G[('stealthy', rate)], name), C.arr_stat(G[('fluid', rate)], name)])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--outdir', default=str(DATA / 'ex'))
    ap.add_argument('--nperm', type=int, default=20000)
    args = ap.parse_args()
    out = Path(args.outdir)
    NP = args.nperm
    D = L.add_state(L.load_ex())
    A_all = C.all_assignments()
    lines = ['# ex_audit.py: window and trapping controls (descriptive; no simulation)']
    lines += L.provenance([__file__, C.__file__, L.__file__, HERE / 'ex_tests.py', HERE / 'fastks.py', Path(permks.__file__)])
    lines += L.input_provenance(D)
    rng_b = np.random.default_rng(20261212)
    T_high = np.mean([r['t_end'] for r in D['runs'] if r['rate'] == R_HIGH])
    # injection time of grain id = id / (rate Lx): check against state.dat
    err = max(float(np.abs(r['t_inj'] - r['id'] / (r['rate'] * L.LX)).max()) for r in D['runs'])
    lines.append(f'# T_high (mean t_end of the 100 high-rate runs) = {T_high:.1f}; max |t_inject(state.dat) - id/(rate Lx)| over the 300 runs = {err:.3f}')
    tend = {rate: np.mean([r['t_end'] for r in D['runs'] if r['rate'] == rate]) for rate in C.RATES}
    lines.append('# mean t_end by rate: ' + ', '.join(f'{rate:g}: {tend[rate]:.0f}' for rate in C.RATES))
    tsv = []

    def window_ok(r):
        if r['rate'] == R_HIGH:
            return ~r['trapped']
        W = T_high - r['id'] / (R_HIGH * L.LX)
        return (~r['trapped']) & (r['t_exit'] <= W)
    G_own = group(D, None)
    G_com = group(D, None, exit_ok=window_ok)
    # ---------------------------------------------------------------- A
    lines.append('## A. own window / common window (the window of the high rate); per class and rate')
    lines.append('columns: class rate | transmission (mean over arrangements +- SE) | sd of ln t (mean over arrangements +- SE) | mean of ln t | q99 of t (pooled; bootstrap SE over arrangements) | q99 x rate x Lx (grains fed after)')
    for tag, G in (('own', G_own), ('common', G_com)):
        for cls in C.CLASSES:
            for rate in C.RATES:
                g = G[(cls, rate)]
                tr, sd, ml = (C.arr_stat(g, n) for n in ('transm', 'sd_logt', 'mean_logt'))
                q99 = np.quantile(np.concatenate(g['t']), 0.99)
                qb = np.array([np.quantile(np.concatenate([g['t'][i] for i in rng_b.integers(0, 10, 10)]), 0.99) for _ in range(500)])
                se = lambda v: v.std(ddof=1) / np.sqrt(10)
                lines.append(f'{tag:6s} {cls:9s} {rate:.9f} | {tr.mean():.4f}+-{se(tr):.4f} | {sd.mean():.3f}+-{se(sd):.3f} | {ml.mean():.4f}+-{se(ml):.4f} | {q99:.0f}+-{qb.std(ddof=1):.0f} | {q99 * rate * L.LX:.0f}')
                tsv.append((tag, cls, rate, tr.mean(), se(tr), sd.mean(), se(sd), ml.mean(), se(ml), q99, qb.std(ddof=1)))
    lines.append('## A. low -> high within a class at the SAME window (paired by arrangement, exact sign-flip p; the high rate is measured) -- compare with the own-window rows of ex_rates.txt')
    import itertools
    signs = np.where(np.array(list(itertools.product([False, True], repeat=10))), -1.0, 1.0)
    for name in ('transm', 'sd_logt', 'mean_logt'):
        for cls in C.CLASSES:
            vals = {tag: [C.arr_stat(G[(cls, r)], name) for r in C.RATES] for tag, G in (('own', G_own), ('common', G_com))}
            for tag in ('own', 'common'):
                d = vals[tag][2] - vals[tag][0]
                p = np.mean(np.abs(signs @ d) >= abs(d.sum()) - 1e-12)
                lines.append(f'{name} {cls} {tag:6s} low->high: {d.mean():+.4f} +- {d.std(ddof=1) / np.sqrt(10):.4f} | p={p:.4f}')
                tsv.append(('lowhigh_' + tag, cls, name, d.mean(), d.std(ddof=1) / np.sqrt(10), p))
    lines.append('## A. stealthy vs fluid at the common window (arrangement-level, exact p over 184756 assignments)')
    for name in ('transm', 'sd_logt', 'mean_logt'):
        for rate in C.RATES:
            v = vec(G_com, rate, name)
            lines.append(f'{name} {rate:.9f}: stealthy {v[:10].mean():.4f}, fluid {v[10:].mean():.4f}, fluid-stealthy {v[10:].mean() - v[:10].mean():+.4f} | p={exact_p(v, A_all):.4f}')
    # tail share: P(300 < t < 1100), grains of id >= 200 with own window >= 1200
    lines.append('## D. tail check: share of the grains of id >= 200 with own window >= 1200 that exit with 300 < t < 1100; arrangement-level, exact p')
    for rate in C.RATES:
        v = []
        for cls in C.CLASSES:
            for a in range(10):
                num = den = 0
                for r in D['runs']:
                    if r['cls'] == cls and r['rate'] == rate and r['arr'] == a:
                        s = (r['id'] >= 200) & ((r['t_end'] - r['t_inj']) >= 1200)
                        den += int(s.sum())
                        num += int((s & ~r['trapped'] & (r['t_exit'] > 300) & (r['t_exit'] < 1100)).sum())
                v.append(num / den)
        v = np.array(v)
        d, se, lo, hi, df = welch_ci(v[:10], v[10:])
        lines.append(f'{rate:.9f}: stealthy {v[:10].mean():.4f}, fluid {v[10:].mean():.4f}, ratio {v[10:].mean() / v[:10].mean():.2f} | p={exact_p(v, A_all):.4f}')
        tsv.append(('tail300_1100', rate, v[:10].mean(), v[10:].mean(), exact_p(v, A_all)))
    # ---------------------------------------------------------------- B
    lines.append('## B. trapping by order of injection: % of the grains of the block that are trapped (mean over the 10 arrangements +- SE)')
    blocks = [('first200', lambda r: r['id'] < 200), ('central', lambda r: (r['id'] >= 200) & (r['id'] < 1800)), ('last200', lambda r: r['id'] >= 1800)]
    GB = {b: group(D, None, sel=f) for b, f in blocks}
    for rate in C.RATES:
        for cls in C.CLASSES:
            cells = []
            for b, _ in blocks:
                tr = 100 * (1 - C.arr_stat(GB[b][(cls, rate)], 'transm'))
                cells.append(f'{b} {tr.mean():.2f}+-{tr.std(ddof=1) / np.sqrt(10):.2f}')
                tsv.append(('block_trapped', cls, rate, b, tr.mean(), tr.std(ddof=1) / np.sqrt(10)))
            lines.append(f'{rate:.9f} {cls:9s} ' + ' | '.join(cells))
    lines.append('## B. class comparison of the trapped share of the first 200 grains (arrangement-level, exact p) and share of exited grains with t > 300 by block')
    for rate in C.RATES:
        v = 100 * (1 - vec(GB['first200'], rate, 'transm'))
        d, se, lo, hi, df = welch_ci(v[:10], v[10:])
        lines.append(f'{rate:.9f}: first 200 trapped %: stealthy {v[:10].mean():.2f}, fluid {v[10:].mean():.2f}, diff {d:+.2f} [{lo:+.2f}, {hi:+.2f}] | p={exact_p(v, A_all):.4f}')
    for b, _ in blocks:
        cells = []
        for rate in C.RATES:
            for cls in C.CLASSES:
                g = GB[b][(cls, rate)]
                tt = np.concatenate(g['t'])
                cells.append(f'{rate:.2g}/{cls[0]} {100 * np.mean(tt > 300):.1f}')
        lines.append(f'share of exited with t>300 (%), {b}: ' + ', '.join(cells))
    # sensitivity: central grains only
    lines.append('## B. SENSITIVITY: the class comparisons on the central grains only (id 200-1799), own window. Transmission = exited / (1600 x 5).')
    GS = GB['central']
    n_arr = 20
    label = np.arange(n_arr) >= 10
    rng = np.random.default_rng(20261210)
    LABS = np.array([rng.permutation(label) for _ in range(NP)])
    lines.append(f'# {NP} random permutations (seed 20261210, as ex_tests.py); chi-square bins merged to >= 20 pooled grains on the central grains')
    for obs in ('dx', 't'):
        Ds, Dp, Xs, Xp, nb = [], [], [], [], []
        for rate in C.RATES:
            arrs = [GS[('stealthy', rate)][obs][i] for i in range(10)] + [GS[('fluid', rate)][obs][i] for i in range(10)]
            vals = np.concatenate(arrs)
            arr = np.concatenate([np.full(len(x), i) for i, x in enumerate(arrs)])
            cum, npa = fastks.cum_matrix(vals, arr, n_arr)
            Ds.append(fastks.ks_labels(cum, npa, label)[0])
            Dp.append(fastks.ks_labels(cum, npa, LABS))
            edges = C.DX_EDGES if obs == 'dx' else C.LT_EDGES
            tr = (lambda x: x) if obs == 'dx' else np.log10
            cnt = np.array([C.counts_with_overflow(tr(x), edges) for x in arrs])
            grp = C.merge_bins(cnt.sum(axis=0))
            cm = np.stack([np.bincount(grp, weights=cnt[i], minlength=grp.max() + 1) for i in range(n_arr)])
            Xs.append(fastks.chi2_labels(cm, label)[0])
            Xp.append(fastks.chi2_labels(cm, LABS))
            nb.append(int(grp.max() + 1))
        Ds, Dp, Xs, Xp = np.array(Ds), np.stack(Dp, axis=1), np.array(Xs), np.stack(Xp, axis=1)
        pD, minD = T.minp_adjust(Ds, Dp)
        pX, minX = T.minp_adjust(Xs, Xp)
        hD, hX = C.holm(pD), C.holm(pX)
        for j, rate in enumerate(C.RATES):
            lines.append(f'central, {obs}: {rate:.9f} | KS D={Ds[j]:.4f} p={pD[j]:.4f}+-{permks.mc_se(pD[j], NP):.4f} holm={hD[j]:.4f} | chi2={Xs[j]:.1f} ({nb[j]} bins) p={pX[j]:.4f}+-{permks.mc_se(pX[j], NP):.4f} holm={hX[j]:.4f}')
            tsv.append(('central_' + obs, rate, Ds[j], pD[j], hD[j], Xs[j], pX[j], hX[j]))
        lines.append(f'central, {obs}: min-p over rates: KS {minD:.4f}, chi2 {minX:.4f}')
    for name in C.ARR_STATS:
        vs = [vec(GS, rate, name) for rate in C.RATES]
        ps = np.array([exact_p(v, A_all) for v in vs])
        h = C.holm(ps)
        for j, rate in enumerate(C.RATES):
            v = vs[j]
            d, se, lo, hi, df = welch_ci(v[:10], v[10:])
            lines.append(f'central, {name}: {rate:.9f} | stealthy {v[:10].mean():.5g}, fluid {v[10:].mean():.5g}, fluid-stealthy {d:+.4g} +- {se:.3g} | p={ps[j]:.4f} holm={h[j]:.4f}')
            tsv.append(('central_arr_' + name, rate, d, se, ps[j], h[j]))
    # ---------------------------------------------------------------- C
    lines.append('## C. Welch 95 % intervals of the class effects per arrangement, full data (fluid - stealthy; ratio = exp of the interval of the difference of ln sd)')
    for rate in C.RATES:
        for name, lab in (('logsd_dx', 'ratio of sd of dx (fluid/stealthy)'), ('mean_dx', 'difference of the mean of dx (d)'), ('transm', 'difference of the transmission'),
                          ('mean_logt', 'difference of the mean of ln t'), ('sd_logt', 'difference of the sd of ln t')):
            v = vec(G_own, rate, name)
            d, se, lo, hi, df = welch_ci(v[:10], v[10:])
            if name == 'logsd_dx':
                lines.append(f'{rate:.9f} {lab}: {np.exp(d):.4f} [{np.exp(lo):.4f}, {np.exp(hi):.4f}] (Welch df {df:.1f})')
                tsv.append(('ci', rate, name, np.exp(d), np.exp(lo), np.exp(hi)))
            else:
                lines.append(f'{rate:.9f} {lab}: {d:+.4f} [{lo:+.4f}, {hi:+.4f}] (Welch df {df:.1f})')
                tsv.append(('ci', rate, name, d, lo, hi))
    # ---------------------------------------------------------------- D
    lines.append('## D. share of the exited grains with log10 t > 3.6 (beyond the ECDF of the figure), pooled, by class and rate')
    for rate in C.RATES:
        cells = []
        for cls in C.CLASSES:
            tt = np.concatenate(G_own[(cls, rate)]['t'])
            cells.append(f'{cls} {100 * np.mean(np.log10(tt) > 3.6):.2f} % (max log10 t = {np.log10(tt.max()):.2f})')
        lines.append(f'{rate:.9f}: ' + '; '.join(cells))
    lines.append('## D. grains inside the board from the simulator log ("t = ...: N of 2000 grains done, M inside"): mean over the progress lines (last line excluded) of M, per run; range over the runs of each condition')
    for rate in C.RATES:
        for cls in C.CLASSES:
            ms = []
            for r in D['runs']:
                if r['cls'] == cls and r['rate'] == rate:
                    ins = [int(m.group(1)) for m in re.finditer(r'grains done, (\d+) inside', (L.RUNS / 'runs' / r['name'] / 'log.out').read_text())]
                    ms.append(np.mean(ins[:-1]) if len(ins) > 1 else np.nan)
            ms = np.array(ms)
            lines.append(f'{rate:.9f} {cls:9s}: mean {np.nanmean(ms):.1f}, runs {np.nanmin(ms):.1f}-{np.nanmax(ms):.1f}')
            tsv.append(('inside', cls, rate, np.nanmean(ms), np.nanmin(ms), np.nanmax(ms)))
    (out / 'ex_audit.txt').write_text('\n'.join(lines) + '\n')
    with open(out / 'ex_audit.tsv', 'w') as f:
        for l in lines[:6]:
            if l.startswith('# provenance') or l.startswith('# input'):
                f.write(l + '\n')
        f.write('# rows of mixed kinds: first field = kind (own/common: tag class rate transm se sd_logt se mean_logt se q99 se_q99; see ex_audit.txt)\n')
        for r in tsv:
            f.write(' '.join(f'{x:.6g}' if isinstance(x, (float, np.floating)) else str(x) for x in r) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
