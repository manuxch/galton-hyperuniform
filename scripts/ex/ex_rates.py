#!/usr/bin/env python3
"""Dependence on the feed rate within each class, and the class x rate interaction (descriptive).

    ex_rates.py [--outdir data/ex]

The same 10 arrangements per class are used at the three feed rates, so the comparison between rates is PAIRED by
arrangement (the arrangement fixes a large part of the result: see the variance components of ex_descriptive.txt).
1. Within a class, between two rates: for each arrangement-level statistic (mean dx, ln sd dx, transmission, mean ln t,
   sd ln t) the paired difference per arrangement; mean +- SE (sd/sqrt(10)); exact sign-flip permutation p (all 2^10 = 1024
   sign patterns; the smallest possible two-sided p is 2/1024 = 0.002). Grain level: KS distance D between the pooled grains
   of the two rates, with the p from swapping the two rates inside each arrangement (all 1024 swaps, exact), for dx and t_exit.
   Holm over the three rate pairs within each statistic and class.
2. Interaction class x rate: the arrangement-level statistic is regressed on log10(feed rate) (least squares through the three
   points) for every arrangement; the 10 slopes of each class are compared with |Welch t| and the EXACT permutation p
   (184756 assignments); Holm over the five statistics. Estimates: mean slope per class +- SE, and the difference.
3. Persistence of the arrangement effect: Pearson r (n = 10) between the arrangement values at two rates, per class.
4. Ratio of the scatter (sd) between arrangements of the mean dx, fluid / stealthy, with the exact permutation p.
The p values are descriptive.
"""
import argparse
import itertools
import sys
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hgpaths import DATA  # noqa: E402
import ex_common as C  # noqa: E402
import ex_load as L  # noqa: E402
import fastks  # noqa: E402

PAIRS = [(0, 1), (1, 2), (0, 2)]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--outdir', default=str(DATA / 'ex'))
    args = ap.parse_args()
    out = Path(args.outdir)
    D = L.add_state(L.load_ex())
    G = C.grouped(D, state=True)
    lines = ['# ex_rates.py: dependence on the feed rate and class x rate interaction (descriptive)']
    lines += L.provenance([__file__, C.__file__, L.__file__, HERE / 'fastks.py'])
    lines += L.input_provenance(D)
    lines.append('# paired by arrangement; exact permutations (1024 sign flips / swaps; 184756 class assignments), no Monte Carlo error')
    flips = np.array(list(itertools.product([False, True], repeat=10)))            # (1024, 10)
    signs = np.where(flips, -1.0, 1.0)
    tsv = []
    # ---- per-arrangement values table (for the figure)
    with open(out / 'ex_arrangements.tsv', 'w') as f:
        for l in lines[1:]:
            if l.startswith('# provenance') or l.startswith('# input'):
                f.write(l + '\n')
        f.write('# per-arrangement statistics (5 seeds pooled; exited grains); mean_dx and sd_dx in units of d; transm = exited / 2000 per seed\n')
        f.write('# columns: class arrangement feed_rate mean_dx sd_dx transm mean_lnt sd_lnt n_pile\n')
        for cls in C.CLASSES:
            for rate in C.RATES:
                g = G[(cls, rate)]
                v = {n: C.arr_stat(g, n) for n in C.ARR_STATS}
                for a in range(10):
                    f.write(f"{cls} {a} {rate:.9f} {v['mean_dx'][a]:.5f} {np.exp(v['logsd_dx'][a]):.5f} {v['transm'][a]:.6f} "
                            f"{v['mean_logt'][a]:.5f} {v['sd_logt'][a]:.5f} {g['n_pile'][a]}\n")
    # ---- 1. paired, within class
    lines.append('## 1. within a class, between feed rates (paired by arrangement): mean of (rate_b - rate_a) over the 10 arrangements +- SE; exact sign-flip p; Holm over the 3 rate pairs')
    for name in C.ARR_STATS:
        for cls in C.CLASSES:
            vals = [C.arr_stat(G[(cls, r)], name) for r in C.RATES]
            ps, rowsx = [], []
            for (i, j) in PAIRS:
                d = vals[j] - vals[i]
                t_obs = abs(d.sum())
                p = np.mean(np.abs(signs @ d) >= t_obs - 1e-12)
                ps.append(p)
                rowsx.append((i, j, d.mean(), d.std(ddof=1) / np.sqrt(10)))
            h = C.holm(np.array(ps))
            for k, (i, j, m, se) in enumerate(rowsx):
                lines.append(f'{name} {cls} {C.RATE_TAG[C.RATES[i]]}->{C.RATE_TAG[C.RATES[j]]}: {m:+.5g} +- {se:.3g} (from {vals[i].mean():.5g} to {vals[j].mean():.5g}) | p={ps[k]:.4f} | holm={h[k]:.4f}')
                tsv.append(('paired', name, cls, f'{C.RATE_TAG[C.RATES[i]]}->{C.RATE_TAG[C.RATES[j]]}', m, se, ps[k], h[k]))
    lines.append('## 1b. within a class, grains pooled: KS distance D between two feed rates; p = exact swap of the two rates inside each arrangement (1024 swaps)')
    for obs, key in (('dx', 'dx'), ('t_exit', 't')):
        for cls in C.CLASSES:
            ps, rowsx = [], []
            for (i, j) in PAIRS:
                arrs = [G[(cls, C.RATES[i])][key][a] for a in range(10)] + [G[(cls, C.RATES[j])][key][a] for a in range(10)]
                vals = np.concatenate(arrs)
                arr = np.concatenate([np.full(len(x), u) for u, x in enumerate(arrs)])
                cum, npa = fastks.cum_matrix(vals, arr, 20)
                lab_obs = np.arange(20) >= 10
                d_obs = fastks.ks_labels(cum, npa, lab_obs)[0]
                lab_sw = np.concatenate([flips, ~flips], axis=1)       # unit u<10 (rate a) gets `flip`, unit 10+u (rate b) its complement
                d_sw = fastks.ks_labels(cum, npa, lab_sw)
                p = np.mean(d_sw >= d_obs - 1e-12)
                ps.append(p)
                rowsx.append((i, j, d_obs, p))
            h = C.holm(np.array(ps))
            for k, (i, j, d_obs, p) in enumerate(rowsx):
                lines.append(f'KS {obs} {cls} {C.RATE_TAG[C.RATES[i]]} vs {C.RATE_TAG[C.RATES[j]]}: D={d_obs:.5f} | p={p:.4f} | holm={h[k]:.4f}')
                tsv.append(('KS_rates', obs, cls, f'{C.RATE_TAG[C.RATES[i]]}->{C.RATE_TAG[C.RATES[j]]}', d_obs, np.nan, p, h[k]))
    # ---- 2. interaction: slopes against log10 rate
    lines.append('## 2. class x rate interaction: per-arrangement slope of the statistic against log10(feed rate) (least squares through the 3 rates; the feed rate spans a factor 10 = 1 decade)')
    lines.append('columns: statistic | slope stealthy +- SE | slope fluid +- SE | fluid - stealthy +- Welch SE | |t| | p exact (184756 assignments) | Holm over the 5 statistics')
    A_all = C.all_assignments()
    x = np.log10(np.array(C.RATES))
    xc = x - x.mean()
    rows2, ps2 = [], []
    for name in C.ARR_STATS:
        sl = {}
        for cls in C.CLASSES:
            V = np.array([C.arr_stat(G[(cls, r)], name) for r in C.RATES])          # (3, 10)
            sl[cls] = (xc @ V) / (xc @ xc)
        v = np.concatenate([sl['stealthy'], sl['fluid']])
        t_obs = C.welch_t(sl['fluid'], sl['stealthy'])
        p = np.mean(C.welch_t_assign(v, A_all) >= t_obs - 1e-9)
        se = np.sqrt(sl['stealthy'].var(ddof=1) / 10 + sl['fluid'].var(ddof=1) / 10)
        rows2.append((name, sl['stealthy'].mean(), sl['stealthy'].std(ddof=1) / np.sqrt(10), sl['fluid'].mean(), sl['fluid'].std(ddof=1) / np.sqrt(10),
                      sl['fluid'].mean() - sl['stealthy'].mean(), se, t_obs, p))
        ps2.append(p)
    h2 = C.holm(np.array(ps2))
    for r, h in zip(rows2, h2):
        lines.append(f'{r[0]} | {r[1]:+.5g} +- {r[2]:.3g} | {r[3]:+.5g} +- {r[4]:.3g} | {r[5]:+.4g} +- {r[6]:.3g} | |t|={r[7]:.3f} | p={r[8]:.4f} | holm={h:.4f}')
        tsv.append(('interaction', r[0], 'fluid-stealthy', 'slope_per_decade', r[5], r[6], r[8], h))
    # ---- 3. persistence of the arrangement effect
    lines.append('## 3. persistence of the arrangement effect across rates: Pearson r (n = 10 arrangements) of the arrangement value between two rates, by class')
    for name in ('mean_dx', 'logsd_dx', 'transm', 'mean_logt'):
        for cls in C.CLASSES:
            vals = [C.arr_stat(G[(cls, r)], name) for r in C.RATES]
            rr = [stats.pearsonr(vals[i], vals[j])[0] for (i, j) in PAIRS]
            lines.append(f'{name} {cls}: r(low,mid)={rr[0]:+.2f} r(mid,high)={rr[1]:+.2f} r(low,high)={rr[2]:+.2f}   (SE of a null r with n=10 is ~0.33)')
            for (i, j), r_ in zip(PAIRS, rr):
                tsv.append(('persistence', name, cls, f'{C.RATE_TAG[C.RATES[i]]}-{C.RATE_TAG[C.RATES[j]]}', r_, np.nan, np.nan, np.nan))
    # ---- 4. arrangement-to-arrangement scatter of the mean dx: ratio of the sd of the 10 arrangement means, fluid / stealthy
    lines.append('## 4. scatter between arrangements of the mean dx (sd of the 10 arrangement means), fluid / stealthy; statistic |ln ratio|, exact permutation p (184756 assignments); descriptive')
    lab_all = np.concatenate([np.zeros(10, bool), np.ones(10, bool)])
    for rate in C.RATES:
        v = np.concatenate([C.arr_stat(G[('stealthy', rate)], 'mean_dx'), C.arr_stat(G[('fluid', rate)], 'mean_dx')])
        ratio = v[10:].std(ddof=1) / v[:10].std(ddof=1)
        a_sum, a_sq = (~A_all) @ v, (~A_all) @ (v * v)
        b_sum, b_sq = A_all @ v, A_all @ (v * v)
        va = (a_sq - a_sum ** 2 / 10) / 9
        vb = (b_sq - b_sum ** 2 / 10) / 9
        stat_all = np.abs(0.5 * np.log(vb / va))
        p = np.mean(stat_all >= abs(np.log(ratio)) - 1e-9)
        lines.append(f'{rate:.9f}: sd stealthy = {v[:10].std(ddof=1):.3f}, sd fluid = {v[10:].std(ddof=1):.3f}, ratio F/S = {ratio:.3f} | p = {p:.3f}')
        tsv.append(('scatter', 'mean_dx', 'fluid/stealthy', C.RATE_TAG[rate], ratio, np.nan, p, np.nan))
    with open(out / 'ex_rates.tsv', 'w') as f:
        for l in lines:
            if l.startswith('# provenance') or l.startswith('# input'):
                f.write(l + '\n')
        f.write('# columns: kind statistic class contrast value se p p_holm   (kind paired: value = mean paired difference; KS_rates: value = D; interaction: value = fluid - stealthy slope per decade of feed rate; persistence: value = Pearson r)\n')
        for r in tsv:
            f.write(' '.join(f'{v:.6g}' if isinstance(v, (float, np.floating)) else str(v) for v in r) + '\n')
    (out / 'ex_rates.txt').write_text('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
