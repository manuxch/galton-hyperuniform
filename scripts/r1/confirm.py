#!/usr/bin/env python3
"""Preregistered tests of stage R1 (robustness of the stealthy-fluid comparisons to the contact model) and the
descriptive split of stage R1b.

    confirm.py --dilute runs/r1_dilute/runs --pilot runs/pilot_results/pilot/runs \\
               --dense runs/r1_dense/runs --t7 runs/t7_results/t7/runs [--r1b runs/r1b/runs] --work runs/r1_work [--output FILE]
    confirm.py --selftest

Pairs (e, mu), the same for grain-obstacle and grain-grain contacts: (0.3, 0.3), (0.7, 0.3), (0.5, 0.1), (0.5, 0.6); production
(0.5, 0.3) comes from the twin runs (pilot for the dilute arm, T7 arr030-045 for the dense arm), same arrangements and seeds.

  R1-D (dilute)  Ratio of capture probability per V trap, fluid over stealthy, at equal width, trap shape and surroundings (the
                 model "width+shape+surroundings" of scripts/lx_series/trap_capture.py, paper 1 Eq. 4), pooled over the four pairs:
                 Poisson regression with one intercept per pair, the shared covariates and one class term; cluster-robust errors by
                 arrangement. Holds if the 95 % interval of the pooled ratio is above 1. Reversed in a pair if that pair's own
                 ratio has its interval below 1.
  R1-P (dense)   Per pair, pile(stealthy) - pile(fluid) at Phi = 0.01, Welch 95 % interval over the 16 + 16 arrangements. A pair
                 passes if the upper limit is below 0 and the estimate lies within a factor 2 of the production difference on the
                 same arrangements, REF = -0.1063 (T7 arr030-045): in [2 REF, REF / 2] = [-0.2126, -0.0532]. Reversed if the lower
                 limit is above 0.
  Verdict        "holds" if R1-D holds and at least three of the four pairs pass R1-P; "refuted" if any pair is reversed in R1-P
                 or R1-D; otherwise "partial", with the failing pieces named.
Always, descriptive: per pair, the dilute ratio and trapped fraction of each class; the heterogeneity of the dilute ratio over the
pairs (Wald test of the class x pair interaction, 3 df); in dense flow, stealthy - fluid in pile share and T_inf at both Phi, the
change of the pile gap from production on the same arrangements (Welch interval of the per-arrangement changes), and the share
of the piling advantage left in tlo, (tlo - fluid) / (stealthy - fluid). R1b (if given): per class and Phi, the share of the
variance between runs that is frozen disorder, sigma_b^2 / (sigma_b^2 + sigma_w^2), with the estimator of paper 1 Eq. 1 on two
seeds per arrangement (T7 seed and R1b seed).
"""
import argparse
import math
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
from hgpaths import BIN, RUNS  # noqa: E402
sys.path.insert(0, str(ROOT / 'scripts' / 'b1'))
sys.path.insert(0, str(ROOT / 'scripts' / 'lx_series'))
import flow  # noqa: E402
import trap_capture as tc  # noqa: E402

PAIRS = [(0.3, 0.3), (0.7, 0.3), (0.5, 0.1), (0.5, 0.6)]
PRODUCTION = (0.5, 0.3)
REF = -0.1063
BAND = (2 * REF, REF / 2)
F_PILE, F_T = 0.01, 0.03
DENSE_IDX = range(30, 46)
DENSE_CLASSES = ('stealthy', 'fluid', 'tlo')


def tag(e, mu):
    return f'e{e:g}mu{mu:g}'


# ----------------------------------------------------------------------------- decisions

def pair_pass(v):
    """v = (estimate, lo, hi) of pile(stealthy) - pile(fluid)."""
    return v[2] < 0 and BAND[0] <= v[0] <= BAND[1]


def verdict(pooled, per_pair_dilute, per_pair_pile):
    passes = [pair_pass(v) for v in per_pair_pile]
    rev_p = [v[1] > 0 for v in per_pair_pile]
    rev_d = [v[2] < 1 for v in per_pair_dilute]
    d_holds = pooled[1] > 1
    if any(rev_p) or any(rev_d):
        return 'refuted', passes, d_holds
    if d_holds and sum(passes) >= 3:
        return 'holds', passes, d_holds
    return 'partial', passes, d_holds


# ----------------------------------------------------------------------------- run selection

def link_runs(src, dst, keep):
    """Symlink into dst the run directories of src whose name satisfies keep(name)."""
    dst.mkdir(parents=True, exist_ok=True)
    n = 0
    for rd in sorted(Path(src).iterdir()):
        if keep(rd.name) and (rd / 'trajectories.dat').exists():
            link = dst / rd.name
            if not link.exists():
                link.symlink_to(rd.resolve())
            n += 1
    return n


def idx_of(params_dir):
    stem = Path(flow.read_params(params_dir / 'params.in')['obstacle_file']).stem
    return int(re.search(r'_arr(\d+)', stem)[1])


# ----------------------------------------------------------------------------- dilute arm

def sites_for(runs_dir, arrays, out):
    if not (out / 'summary.dat').exists():
        subprocess.run([sys.executable, str(ROOT / 'scripts' / 'lx_series' / 'trap_shapes.py'), '--runs', str(runs_dir),
                        '--arrays', str(arrays), '--out', str(out), '--traj-convert', str(BIN / 'traj_convert'),
                        '-j', str(os.cpu_count())], check=True)
    d = tc.read_sites(out)
    keep = np.isin(d['class'], ['stealthy', 'fluid']) & (d['flux'] > 0)
    d = {k: v[keep] for k, v in d.items()}
    summ = [line.split() for line in (out / 'summary.dat').read_text().splitlines() if not line.startswith('#')]
    frac = {}
    for c in ('stealthy', 'fluid'):
        rows = [r for r in summ if r[1] == c]
        frac[c] = (sum(int(r[8]) for r in rows) / sum(int(r[7]) for r in rows), len(rows))
    return d, frac


def design(d):
    Zs = np.column_stack([tc.dummies(d['margin'], tc.MARGIN_BINS), tc.dummies(d['gap'], tc.GAP_BINS),
                          tc.dummies(np.minimum(d['clear'], 1e8), tc.CLEAR_BINS)])
    Ze = np.column_stack([(d[e] - d[e].mean()) / d[e].std() for e in tc.ENV])
    return np.column_stack([Zs, Ze])


def robust_cov(X, y, mu, H, groups):
    S = X * (y - mu)[:, None]
    _, inv = np.unique(groups, return_inverse=True)
    G = np.zeros((inv.max() + 1, X.shape[1]))
    np.add.at(G, inv, S)
    Hi = np.linalg.inv(H)
    return Hi @ (G.T @ G) @ Hi


def fit(d, extra_cols):
    """Poisson fit of captures; returns (beta, cov) with the columns [extra_cols..., covariates]."""
    y, off = d['captures'], np.log(d['N'] * d['flux'])
    X = np.column_stack(extra_cols + [design(d)])
    beta, mu, H = tc.poisson_irls(X, y, off)
    return beta, robust_cov(X, y, mu, H, d['arr'])


def ratio(beta, cov, k):
    s = math.sqrt(cov[k, k])
    return tuple(math.exp(beta[k] + z * 1.96 * s) for z in (0, -1, 1))


def dilute_arm(dilute_dir, pilot_dir, arrays, work):
    per, frac = {}, {}
    sets = [(PRODUCTION, pilot_dir, lambda n: '_rho0.2_' in n and (n.startswith('stealthy_') or n.startswith('fluid_')))]
    sets += [(p, dilute_dir, (lambda t: lambda n: f'-{t}_' in n)(tag(*p))) for p in PAIRS]
    data = {}
    for p, src, keep in sets:
        links = work / 'links' / f'dilute_{tag(*p)}'
        link_runs(src, links, keep)
        d, fr = sites_for(links, arrays, work / 'sites' / f'dilute_{tag(*p)}')
        data[p], frac[p] = d, fr
        cls = (d['class'] == 'fluid').astype(float)
        beta, cov = fit(d, [np.ones(len(cls)), cls])
        per[p] = ratio(beta, cov, 1)
    # pooled over the four pairs: one intercept per pair, shared covariates, one class term
    keys = list(data[PAIRS[0]])
    pool = {k: np.concatenate([data[p][k] for p in PAIRS]) for k in keys}
    pid = np.concatenate([np.full(len(data[p]['captures']), j) for j, p in enumerate(PAIRS)])
    cls = (pool['class'] == 'fluid').astype(float)
    inter = [(pid == j).astype(float) for j in range(len(PAIRS))]
    beta, cov = fit(pool, inter + [cls])
    pooled = ratio(beta, cov, len(PAIRS))
    # heterogeneity: class x pair interaction (pairs 2..4), Wald test
    beta_h, cov_h = fit(pool, inter + [cls] + [cls * (pid == j) for j in range(1, len(PAIRS))])
    k = slice(len(PAIRS) + 1, 2 * len(PAIRS))
    b, V = beta_h[k], cov_h[k, k]
    w = float(b @ np.linalg.solve(V, b))
    het = (w, len(PAIRS) - 1, float(stats.chi2.sf(w, len(PAIRS) - 1)))
    return per, pooled, het, frac


# ----------------------------------------------------------------------------- dense arm

def dense_runs(src, work, name, keep):
    links = work / 'links' / name
    link_runs(src, links, keep)
    return flow.load([links], dense=True)


def vals(runs, cls, rate, key):
    return {r['idx']: r[key] for r in runs if r['cls'] == cls and r['rate'] == rate and np.isfinite(r.get(key, math.nan))}


def diff(runs, rate, key, a='stealthy', b='fluid'):
    return flow.welch_interval(list(vals(runs, a, rate, key).values()), list(vals(runs, b, rate, key).values()))


def change(runs, ref, rate, key):
    """Welch interval of (stealthy change) - (fluid change), the change per arrangement from production."""
    ch = {}
    for c in ('stealthy', 'fluid'):
        new, old = vals(runs, c, rate, key), vals(ref, c, rate, key)
        ch[c] = [new[i] - old[i] for i in new if i in old]
    return flow.welch_interval(ch['stealthy'], ch['fluid'])


def share(runs, rate):
    m = {c: np.mean(list(vals(runs, c, rate, 'pile').values())) for c in DENSE_CLASSES}
    return (m['tlo'] - m['fluid']) / (m['stealthy'] - m['fluid'])


def split(a, b):
    """sigma_b^2 / (sigma_b^2 + sigma_w^2) from two runs per arrangement (paper 1, Eq. 1), and the two components."""
    idx = sorted(set(a) & set(b))
    x = np.array([[a[i], b[i]] for i in idx])
    o, s2 = x.mean(1), x.var(1, ddof=1) / 2           # mean of two runs and the squared error of that mean
    sb2 = o.var(ddof=1) - s2.mean()
    sw2 = 2 * s2.mean()                                # variance of one run about its arrangement mean
    return sb2 / (sb2 + sw2), sb2, sw2, len(idx)


# ----------------------------------------------------------------------------- report

def fmt(v, sign=True):
    s = '+' if sign else ''
    return f'{v[0]:{s}.4f} [{v[1]:{s}.4f}, {v[2]:{s}.4f}]'


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--dilute')
    ap.add_argument('--pilot')
    ap.add_argument('--dense')
    ap.add_argument('--t7')
    ap.add_argument('--r1b')
    ap.add_argument('--pilot-arrays', default=str(RUNS / 'arrays' / 'pilot' / 'rho0.2'))
    ap.add_argument('--work', default=str(RUNS / 'r1_work'))
    ap.add_argument('--output')
    ap.add_argument('--selftest', action='store_true')
    args = ap.parse_args()
    if args.selftest:
        return selftest()
    work = Path(args.work)
    lines = ['# R1: robustness of the stealthy-fluid comparisons to the contact model']

    per, pooled, het, frac = dilute_arm(Path(args.dilute), Path(args.pilot), Path(args.pilot_arrays), work)
    in_r7 = lambda n: idx_of(Path(args.t7) / n) in DENSE_IDX  # noqa: E731
    ref = dense_runs(args.t7, work, 'dense_production', lambda n: '_feed_rate' in n and in_r7(n))
    dense = {p: dense_runs(args.dense, work, f'dense_{tag(*p)}', (lambda t: lambda n: f'-d1.2{t}_' in n)(tag(*p))) for p in PAIRS}
    pile = [diff(dense[p], F_PILE, 'pile') for p in PAIRS]
    res, passes, d_holds = verdict(pooled, [per[p] for p in PAIRS], pile)

    lines += ['# preregistered', f'R1 verdict: {res}',
              f'R1-D pooled ratio fluid/stealthy over the four pairs: {fmt(pooled, False)} -> {"holds" if d_holds else "fails"}']
    for p, v, ok in zip(PAIRS, pile, passes):
        lines.append(f'R1-P {tag(*p)}: pile(stealthy) - pile(fluid) at Phi = {F_PILE:g}: {fmt(v)} -> '
                     f'{"pass" if ok else "fail"} (band [{BAND[0]:.4f}, {BAND[1]:.4f}])')
    lines += ['# descriptive, dilute (production = pilot runs)',
              '# pair ratio_fluid_over_stealthy lo hi trapped_stealthy trapped_fluid arrangements']
    for p in [PRODUCTION] + PAIRS:
        lines.append(f'{tag(*p)} {per[p][0]:.4f} {per[p][1]:.4f} {per[p][2]:.4f} {frac[p]["stealthy"][0]:.4f} '
                     f'{frac[p]["fluid"][0]:.4f} {frac[p]["stealthy"][1]}+{frac[p]["fluid"][1]}')
    lines.append(f'heterogeneity of the ratio over the four pairs: Wald {het[0]:.2f}, {het[1]} df, p = {het[2]:.3g}')
    lines += ['# descriptive, dense (production = T7 arr030-045)',
              '# pair Phi pile_s-f T_inf_s-f pile_gap_change_from_production tlo_share']
    for p, runs in [(PRODUCTION, ref)] + [(p, dense[p]) for p in PAIRS]:
        for rate in (F_PILE, F_T):
            chg = 'production' if p == PRODUCTION else fmt(change(runs, ref, rate, 'pile'))
            lines.append(f'{tag(*p)} {rate:g} {fmt(diff(runs, rate, "pile"))} {fmt(diff(runs, rate, "T_inf"))} {chg} '
                         f'{share(runs, rate):.3f}')
    if args.r1b:
        second = dense_runs(args.r1b, work, 'dense_r1b', lambda n: '_feed_rate' in n)
        lines += ['# R1b: share of the between-run variance that is frozen disorder (two seeds per arrangement)',
                  '# class Phi observable share sigma_b2 sigma_w2 arrangements']
        for c in DENSE_CLASSES:
            for rate in (F_PILE, F_T):
                for key in ('pile', 'T_inf'):
                    s = split(vals(ref, c, rate, key), vals(second, c, rate, key))
                    lines.append(f'{c} {rate:g} {key} {s[0]:.3f} {s[1]:.3g} {s[2]:.3g} {s[3]}')
    text = '\n'.join(lines) + '\n'
    print(text, end='')
    if args.output:
        Path(args.output).write_text(text)


def selftest():
    ok = (-0.12, -0.15, -0.09)
    big = (-0.25, -0.30, -0.20)
    zero = (-0.01, -0.04, 0.02)
    flip = (0.05, 0.02, 0.08)
    up, down = (1.04, 1.01, 1.07), (0.95, 0.92, 0.98)
    assert pair_pass(ok) and not pair_pass(big) and not pair_pass(zero)
    assert verdict(up, [up] * 4, [ok, ok, ok, zero])[0] == 'holds'
    assert verdict(up, [up] * 4, [ok, ok, big, zero])[0] == 'partial'
    assert verdict((1.02, 0.99, 1.05), [up] * 4, [ok] * 4)[0] == 'partial'
    assert verdict(up, [up] * 4, [ok, ok, ok, flip])[0] == 'refuted'
    assert verdict(up, [up, up, up, down], [ok] * 4)[0] == 'refuted'
    rng = np.random.default_rng(1)
    m = rng.normal(0, 0.05, 400)
    a = dict(enumerate(m + rng.normal(0, 0.03, 400)))
    b = dict(enumerate(m + rng.normal(0, 0.03, 400)))
    s = split(a, b)
    assert abs(s[1] - 0.05 ** 2) < 6e-4 and abs(s[2] - 0.03 ** 2) < 3e-4, s
    print('selftest passed')


if __name__ == '__main__':
    main()
