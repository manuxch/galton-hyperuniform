#!/usr/bin/env python3
"""Comparison of two conditions (classes) from galton_stats --per-arrangement tables.

    compare_classes.py A.arr B.arr [options]

Each table has one row per arrangement and observable: the value from all its trajectories and
its standard error from galton_stats' inner bootstrap (launch.py collect writes them as
OUT/collect/<condition>.arr). For each selected observable, with the arrangements as the
independent units (two-level ensemble):

  mean     average over arrangements of the per-arrangement value, per class
  diff     mean_B - mean_A, with a percentile interval and a two-sided p-value from a bootstrap
           that resamples the arrangements of each class independently (each per-arrangement value
           already carries its trajectory noise, so this is the nested bootstrap at this level)
  var_b    between-arrangement variance: variance of the values minus their mean squared error
           (the frozen disorder; floored at 0), per class, with bootstrap intervals
  ratio    var_b(B) / var_b(A), the self-averaging comparison, with a bootstrap interval

--mde adds the minimum detectable effect for a design of M arrangements and n trajectories per
arrangement per class, from the variances measured here (sigma_b^2 and the per-trajectory
sigma_w^2 = n_m se_m^2), at significance alpha (two-sided) and the given power:
  difference of means:  (z_{1-alpha/2} + z_power) sqrt(sum_c [sigma_b,c^2 / M + sigma_w,c^2 / (M n)])
  ratio of var_b:       exp((z_{1-alpha/2} + z_power) sqrt(sum_c s_c^2)), with
                        s_c = sqrt(2 / (M - 1)) (sigma_b,c^2 + sigma_w,c^2 / n) / sigma_b,c^2
                        the standard error of log var_b (Gaussian values).
The p-values are per observable: with many observables, only those fixed in advance are tests;
the rest is description.
"""
import argparse
import math
import sys
from pathlib import Path

import numpy as np

PRIMARY = ['var_dx@deepest', 'alpha2@deepest', 'reached@deepest', 'D_eff', 'beta', 'l_x', 'v_y_fit',
           'trapped_fraction', 't_exit_mean']


def read_table(path):
    """{(observable, where): (values, se, n)} with arrays over arrangements, plus the depth list."""
    rows = {}
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        sha, n, name, where, value, se = line.split()
        rows.setdefault((name, where), []).append((sha, int(n), float(value), float(se)))
    if not rows:
        sys.exit(f'{path}: no rows')
    shas = None
    out = {}
    for key, lst in rows.items():
        s = [r[0] for r in lst]
        if shas is None:
            shas = s
        elif s != shas:
            sys.exit(f'{path}: {key} does not list the same arrangements')
        out[key] = (np.array([r[2] for r in lst]), np.array([r[3] for r in lst]), np.array([r[1] for r in lst]))
    if len(set(shas)) != len(shas):
        sys.exit(f'{path}: an arrangement appears twice')
    depths = sorted({float(w) for (_, w) in out if _is_number(w)})
    return out, shas, depths


def _is_number(s):
    try:
        float(s)
        return True
    except ValueError:
        return False


def resolve(selection, depths):
    keys = []
    for item in selection:
        name, _, where = item.partition('@')
        if where == 'deepest':
            where = f'{depths[-1]:g}'
        keys.append((name, where or '-'))
    return keys


def var_between(v, se):
    """Between-arrangement variance: sample variance of the values minus their mean squared error."""
    ok = np.isfinite(v) & np.isfinite(se)
    if ok.sum() < 2:
        return math.nan
    return max(0.0, float(np.var(v[ok], ddof=1) - np.mean(se[ok] ** 2)))


def class_stats(v, se, n):
    ok = np.isfinite(v) & np.isfinite(se)
    return dict(M=int(ok.sum()), mean=float(np.mean(v[ok])) if ok.any() else math.nan,
                var_b=var_between(v, se), var_w=float(np.mean(se[ok] ** 2 * n[ok])) if ok.any() else math.nan,
                n=float(np.mean(n[ok])) if ok.any() else math.nan)


def bootstrap(a, b, B, rng):
    """Replicates of (diff of means, var_b A, var_b B) resampling arrangements per class."""
    (va, sa, _), (vb, sb, _) = a, b
    oka, okb = np.isfinite(va) & np.isfinite(sa), np.isfinite(vb) & np.isfinite(sb)
    va, sa, vb, sb = va[oka], sa[oka], vb[okb], sb[okb]
    ia = rng.integers(0, len(va), size=(B, len(va)))
    ib = rng.integers(0, len(vb), size=(B, len(vb)))
    diff = vb[ib].mean(1) - va[ia].mean(1)
    vba = np.maximum(0, va[ia].var(1, ddof=1) - (sa[ia] ** 2).mean(1)) if len(va) > 1 else np.full(B, np.nan)
    vbb = np.maximum(0, vb[ib].var(1, ddof=1) - (sb[ib] ** 2).mean(1)) if len(vb) > 1 else np.full(B, np.nan)
    return diff, vba, vbb


def pct(x, q):
    x = x[np.isfinite(x)]
    return float(np.quantile(x, q)) if len(x) else math.nan


def fmt(x):
    if isinstance(x, str):
        return x
    if x is None or not math.isfinite(x):
        return 'nan' if x is None or math.isnan(x) else ('inf' if x > 0 else '-inf')
    return f'{x:.6g}'


def z(p):
    """Standard normal quantile (Acklam's rational approximation, |error| < 1.2e-9)."""
    a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02, 1.383577518672690e+02,
         -3.066479806614716e+01, 2.506628277459239e+00]
    b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02, 6.680131188771972e+01,
         -1.328068155288572e+01]
    c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00, -2.549732539343734e+00,
         4.374664141464968e+00, 2.938163982698783e+00]
    d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00, 3.754408661907416e+00]
    if p < 0.02425:
        q = math.sqrt(-2 * math.log(p))
        return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / \
            ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1)
    if p > 1 - 0.02425:
        return -z(1 - p)
    q = p - 0.5
    r = q * q
    return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / \
        (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1)


def mde(sa, sb, M, n, alpha, power):
    k = z(1 - alpha / 2) + z(power)
    se = math.sqrt(sum(s['var_b'] / M + s['var_w'] / (M * n) for s in (sa, sb)))
    d = k * se
    if min(sa['var_b'], sb['var_b']) > 0 and M > 1:
        s2 = sum((2 / (M - 1)) * ((s['var_b'] + s['var_w'] / n) / s['var_b']) ** 2 for s in (sa, sb))
        r = math.exp(k * math.sqrt(s2))
    else:
        r = math.nan
    return d, r


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    ap.add_argument('a', help='per-arrangement table of class A (reference)')
    ap.add_argument('b', help='per-arrangement table of class B')
    ap.add_argument('--labels', default=None, help='names of A and B, comma separated (default: file stems)')
    ap.add_argument('--observables', default=','.join(PRIMARY),
                    help='comma-separated name[@where]; where = a depth, "exit", "deepest" or nothing '
                         '(global). "all" for every observable. Default: ' + ','.join(PRIMARY))
    ap.add_argument('--bootstrap', type=int, default=10000)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--confidence', type=float, default=0.95)
    ap.add_argument('--mde', action='store_true', help='add the minimum detectable effects')
    ap.add_argument('--mde-M', default='10,30,100,200', help='arrangements per class')
    ap.add_argument('--mde-n', default='1000,2000,10000', help='trajectories per arrangement')
    ap.add_argument('--alpha', type=float, default=0.05)
    ap.add_argument('--power', type=float, default=0.8)
    ap.add_argument('--output', help='write here instead of standard output')
    a = ap.parse_args()

    ta, sha_a, depths = read_table(a.a)
    tb, sha_b, depths_b = read_table(a.b)
    if depths != depths_b:
        sys.exit('the two tables have different sample depths')
    common = set(sha_a) & set(sha_b)
    if common:
        sys.exit(f'{len(common)} arrangements are in both tables: the classes must be independent')
    la, lb = (a.labels.split(',') if a.labels else (Path(a.a).stem, Path(a.b).stem))
    keys = sorted(set(ta) & set(tb)) if a.observables == 'all' else resolve(a.observables.split(','), depths)
    for k in keys:
        if k not in ta or k not in tb:
            sys.exit(f'observable {k[0]}@{k[1]} not in both tables')
    rng = np.random.default_rng(a.seed)
    tail = (1 - a.confidence) / 2

    out = open(a.output, 'w') if a.output else sys.stdout
    out.write(f'# compare_classes.py\n# A: {la} = {a.a} ({len(sha_a)} arrangements)\n'
              f'# B: {lb} = {a.b} ({len(sha_b)} arrangements)\n'
              f'# bootstrap: {a.bootstrap} (arrangements resampled per class), seed {a.seed}, '
              f'confidence {a.confidence}\n'
              '# columns: observable where M_A M_B mean_A mean_B diff diff_lo diff_hi rel_diff p '
              'var_b_A var_b_A_lo var_b_A_hi var_b_B var_b_B_lo var_b_B_hi ratio ratio_lo ratio_hi\n')
    if min(len(sha_a), len(sha_b)) < 10:
        out.write(f'# warning: {min(len(sha_a), len(sha_b))} arrangements in a class: the bootstrap over so '
                  'few arrangements has few distinct replicates, and its intervals and p-values are not '
                  'reliable (use M >= 10, better 30)\n')
    stats = {}
    for k in keys:
        sa, sb = class_stats(*ta[k]), class_stats(*tb[k])
        stats[k] = (sa, sb)
        diff, vba, vbb = bootstrap(ta[k], tb[k], a.bootstrap, rng)
        d = sb['mean'] - sa['mean']
        fin = diff[np.isfinite(diff)]
        p = min(1.0, 2 * min(np.mean(fin <= 0), np.mean(fin >= 0))) if len(fin) else math.nan
        p = max(p, 1 / a.bootstrap) if math.isfinite(p) else p
        with np.errstate(divide='ignore', invalid='ignore'):
            ratio = np.where(vba > 0, vbb / vba, np.inf)
        r = sb['var_b'] / sa['var_b'] if sa['var_b'] > 0 else math.inf
        row = [k[0], k[1], sa['M'], sb['M'], sa['mean'], sb['mean'], d, pct(diff, tail), pct(diff, 1 - tail),
               d / sa['mean'] if sa['mean'] else math.nan, p,
               sa['var_b'], pct(vba, tail), pct(vba, 1 - tail), sb['var_b'], pct(vbb, tail), pct(vbb, 1 - tail),
               r, pct(ratio, tail), pct(ratio, 1 - tail)]
        out.write(' '.join(fmt(x) if not isinstance(x, int) else str(x) for x in row) + '\n')

    if a.mde:
        Ms = [int(x) for x in a.mde_M.split(',')]
        ns = [int(x) for x in a.mde_n.split(',')]
        out.write(f'\n# minimum detectable effect, alpha {a.alpha} (two-sided), power {a.power}, '
                  'from the variances of these tables\n'
                  '# columns: observable where M n sigma_b_A sigma_b_B sigma_w_A sigma_w_B mde_diff '
                  'mde_rel_diff mde_ratio_var_b\n')
        for k in keys:
            sa, sb = stats[k]
            for M in Ms:
                for n in ns:
                    d, r = mde(sa, sb, M, n, a.alpha, a.power)
                    row = [k[0], k[1], M, n, math.sqrt(sa['var_b']), math.sqrt(sb['var_b']),
                           math.sqrt(sa['var_w']), math.sqrt(sb['var_w']), d,
                           d / abs(sa['mean']) if sa['mean'] else math.nan, r]
                    out.write(' '.join(fmt(x) if not isinstance(x, int) else str(x) for x in row) + '\n')


if __name__ == '__main__':
    main()
