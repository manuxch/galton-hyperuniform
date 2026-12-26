#!/usr/bin/env python3
"""Descriptive statistics of the EX output by class and feed rate (descriptive).

    ex_stats.py [--outdir data/ex] [--boot 2000]

Observables: dx (lateral position at exit, unwrapped, relative to injection_x = Lx/2, grains that exit) and t_exit (time from
injection to exit). Unit = arrangement: the 5 seeds of an arrangement are pooled first, then the 10 arrangements of a class
are pooled for the class value. Uncertainty: bootstrap over the 10 ARRANGEMENTS of the class (B draws with replacement, the
grains of the drawn arrangements pooled, the statistic recomputed; reported: the standard deviation of the B values); for
the moment-based statistics (mean, sd, skewness, excess kurtosis) the delete-one-arrangement jackknife SE is also computed
as a check (printed, not tabulated). Transmission = exited / 2000 per arrangement (5 seeds pooled); its value and SE are the
mean and SD/sqrt(10) over arrangements. Controls: ex_load.load_ex (counts, hashes, dx consistent with x_exit mod Lx).
Seeds of the bootstrap: fixed (20261209).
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

QS = [0.05, 0.25, 0.5, 0.75, 0.95]
QS_T = [0.05, 0.25, 0.5, 0.75, 0.95, 0.99]


def moments(arrs):
    """n, mean, sd (ddof=1), skewness, excess kurtosis of the pooled grains of the list of arrays (from power sums)."""
    n = sum(len(a) for a in arrs)
    s1 = sum(a.sum() for a in arrs)
    m = s1 / n
    c2 = sum(((a - m) ** 2).sum() for a in arrs) / n
    c3 = sum(((a - m) ** 3).sum() for a in arrs) / n
    c4 = sum(((a - m) ** 4).sum() for a in arrs) / n
    return n, m, np.sqrt(c2 * n / (n - 1)), c3 / c2 ** 1.5, c4 / c2 ** 2 - 3.0


def stat_vec_dx(arrs):
    n, m, sd, sk, ku = moments(arrs)
    q = np.quantile(np.concatenate(arrs), QS)
    return np.concatenate([[m, sd, sk, ku], q])


def stat_vec_t(arrs):
    x = np.concatenate(arrs)
    lx = np.log(x)
    return np.concatenate([[x.mean(), x.std(ddof=1), lx.mean(), lx.std(ddof=1)], np.quantile(x, QS_T)])


NAMES_DX = ['mean', 'sd', 'skew', 'exkurt'] + [f'q{int(100 * q):02d}' for q in QS]
NAMES_T = ['mean', 'sd', 'mean_ln', 'sd_ln'] + [f'q{int(100 * q):02d}' for q in QS_T]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--outdir', default=str(DATA / 'ex'))
    ap.add_argument('--boot', type=int, default=2000)
    args = ap.parse_args()
    out = Path(args.outdir)
    D = L.add_state(L.load_ex())
    G = C.grouped(D, state=True)
    rng = np.random.default_rng(20261209)
    lines = ['# ex_stats.py: descriptive statistics by class and feed rate (descriptive)']
    lines += L.provenance([__file__, C.__file__, L.__file__])
    lines += L.input_provenance(D)
    lines.append(f'# bootstrap over the 10 arrangements of the class, B = {args.boot}, seed 20261209; SE = sd of the B replicates')
    rows = []
    jk_notes = []
    for cls in C.CLASSES:
        for rate in C.RATES:
            g = G[(cls, rate)]
            for obs, key, fn, names in (('dx', 'dx', stat_vec_dx, NAMES_DX), ('t_exit', 't', stat_vec_t, NAMES_T)):
                arrs = g[key]
                full = fn(arrs)
                B = np.empty((args.boot, len(full)))
                for b in range(args.boot):
                    idx = rng.integers(0, C.NARR, C.NARR)
                    B[b] = fn([arrs[i] for i in idx])
                se = B.std(axis=0, ddof=1)
                # jackknife (delete one arrangement) of the moment-based statistics
                J = np.array([fn([arrs[i] for i in range(C.NARR) if i != j]) for j in range(C.NARR)])
                se_j = np.sqrt((C.NARR - 1) / C.NARR * ((J - J.mean(axis=0)) ** 2).sum(axis=0))
                for k, nm in enumerate(names):
                    rows.append((cls, rate, obs, nm, full[k], se[k], se_j[k]))
                nmom = 4
                jk_notes.append(f'{cls} {rate:g} {obs}: bootstrap/jackknife SE of ' + ', '.join(
                    f'{names[k]} {se[k]:.4g}/{se_j[k]:.4g}' for k in range(nmom)))
            # arrangement-level values: transmission and its split
            tr = g['n_exit'] / g['n_total']
            ins = (g['n_total'] - g['n_exit'] - g['n_pile']) / g['n_total']
            pile = g['n_pile'] / g['n_total']
            for nm, v in (('transm', tr), ('trapped_inside', ins), ('pile_top', pile)):
                rows.append((cls, rate, 'arr', nm, v.mean(), v.std(ddof=1) / np.sqrt(C.NARR), np.nan))
            rows.append((cls, rate, 'arr', 'n_exit_total', float(g['n_exit'].sum()), np.nan, np.nan))
            rows.append((cls, rate, 'arr', 'n_trapped_total', float((g['n_total'] - g['n_exit']).sum()), np.nan, np.nan))
            rows.append((cls, rate, 'arr', 'n_pile_total', float(g['n_pile'].sum()), np.nan, np.nan))
            # between-arrangement vs within-arrangement (between seeds) scatter of the mean dx and of ln sd dx
            rr = [[r for r in D['runs'] if r['cls'] == cls and r['rate'] == rate and r['arr'] == a] for a in range(C.NARR)]
            m_seed = np.array([[r['dx_inj'][~r['trapped']].mean() for r in x] for x in rr])
            s_seed = np.array([[np.log(r['dx_inj'][~r['trapped']].std(ddof=1)) for r in x] for x in rr])
            for nm, M in (('mean_dx', m_seed), ('logsd_dx', s_seed)):
                between = M.mean(axis=1).std(ddof=1)
                within = np.sqrt((M.var(axis=1, ddof=1)).mean() / L.N_SEED)
                rows.append((cls, rate, 'varcomp', nm + '_between_arr_sd', between, np.nan, np.nan))
                rows.append((cls, rate, 'varcomp', nm + '_within_arr_se5', within, np.nan, np.nan))
    with open(out / 'ex_descriptive.tsv', 'w') as f:
        f.write('# columns: class feed_rate observable statistic value se_boot se_jackknife\n')
        f.write('# dx in units of d (grain diameter), t_exit in reduced time units; observable "arr" = arrangement-level values '
                '(mean over the 10 arrangements, SE = sd/sqrt(10)); "varcomp" = sd of the 10 arrangement means vs the within-arrangement '
                'SE of a 5-seed mean\n')
        for l in lines:
            if l.startswith('# provenance') or l.startswith('# input'):
                f.write(l + '\n')
        for r in rows:
            f.write(f'{r[0]} {r[1]:g} {r[2]} {r[3]} {r[4]:.6g} {r[5]:.4g} {r[6]:.4g}\n')
    # human-readable text
    txt = lines + ['## bootstrap vs jackknife SE of the moment statistics (check)'] + ['# ' + s for s in jk_notes]
    txt.append('## table: value (bootstrap SE)')
    for obs, names in (('dx', NAMES_DX), ('t_exit', NAMES_T)):
        txt.append(f'### {obs}')
        for cls in C.CLASSES:
            for rate in C.RATES:
                vals = {r[3]: (r[4], r[5]) for r in rows if r[0] == cls and r[1] == rate and r[2] == obs}
                txt.append(f'{cls:9s} {rate:.9f} ' + ' '.join(f'{n}={vals[n][0]:.4g}({vals[n][1]:.2g})' for n in names))
    txt.append('### arrangement-level (mean over 10 arrangements, SE = sd/sqrt(10))')
    for cls in C.CLASSES:
        for rate in C.RATES:
            vals = {r[3]: (r[4], r[5]) for r in rows if r[0] == cls and r[1] == rate and r[2] == 'arr'}
            txt.append(f'{cls:9s} {rate:.9f} ' + ' '.join(f'{n}={vals[n][0]:.5g}({vals[n][1]:.2g})' for n in ('transm', 'trapped_inside', 'pile_top'))
                       + f' n_exit={int(vals["n_exit_total"][0])} n_trapped={int(vals["n_trapped_total"][0])} n_pile={int(vals["n_pile_total"][0])}')
    txt.append('### variance components (sd of the 10 arrangement means vs the SE expected from seeds alone)')
    for cls in C.CLASSES:
        for rate in C.RATES:
            vals = {r[3]: r[4] for r in rows if r[0] == cls and r[1] == rate and r[2] == 'varcomp'}
            txt.append(f'{cls:9s} {rate:.9f} ' + ' '.join(f'{k}={v:.4g}' for k, v in vals.items()))
    (out / 'ex_descriptive.txt').write_text('\n'.join(txt) + '\n')
    print('\n'.join(txt))


if __name__ == '__main__':
    main()
