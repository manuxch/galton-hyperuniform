#!/usr/bin/env python3
"""Preregistered tests of stage T2, second part.

    arrival.py --runs DIR [DIR ...] --arrays ARRAYS_DIR --sites SITES_DIR [--p2d PERSISTENCE2D]
               [--half dev|confirm|all] [--output FILE]
    arrival.py --selftest

--runs: directories of the simulator runs (each with traps.dat, written with `trap_file`); --arrays: the
obstacle files (class by directory name, and the barrier of each trap from persistence2D height_exact, as in
barrier_capture.py); --sites: the .sites files of trap_shapes.py (shape and surroundings of each V trap).
A visit is a grain within trap_radius of a trap site; E = |v|^2 / 2 + dy is the energy of the grain on entry
above the rest point (m = g = d = 1) and phi the angle of its velocity from the downward vertical.

  T2b  per-arrangement mean of log E (and of phi) of the two classes: Welch test, Holm over the two. Supported if
       the test of E has Holm p < 0.01 and the relative difference of E exceeds 2 %; refuted if the 95 % interval
       of that relative difference lies within +-1 %; otherwise inconclusive.
  T2c  Poisson regression (log link, cluster-robust by arrangement) of the captures on the visits, aggregated by
       (trap, E bin, phi bin), which is exact for categorical bins: M0 with the trap variables, M1 with in
       addition the E bins (8) and phi bins (6). Bin edges are quantiles of the 'dev' half (arrangements
       whose sha256_body starts with an even hex digit); 'confirm' (odd) is read once. The class ratio
       (second class over first) of M1 is supported if its 95 % interval contains 1 and it lies within
       0.01 of 1, refuted if the interval excludes 1 and it exceeds 1.02, otherwise inconclusive.
  Also, always: the decomposition of the ratio of captures per trap into visits per trap and captures per visit.

--selftest builds synthetic visit tables (a class effect that acts only through the arrival energy; one that
acts only on the capture; none) and checks the verdicts of both tests. Known limit of the design: eight
E bins leave some residual confounding when capture depends strongly on E; the result reports M0 and M1 side by side.
"""
import argparse
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'lx_series'))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import trap_capture as tc  # noqa: E402
from hgpaths import P2D  # noqa: E402

E_BINS, PHI_BINS = 8, 6


# ----------------------------------------------------------------------------- statistics

def welch(a, b):
    """Welch t, degrees of freedom, two-sided p-value (normal-tail approximation for the large df here)."""
    ma, mb = a.mean(), b.mean()
    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
    se = math.sqrt(va + vb)
    t = (mb - ma) / se
    p = math.erfc(abs(t) / math.sqrt(2))
    return mb - ma, se, t, p


def holm(ps):
    order = np.argsort(ps)
    out = np.empty(len(ps))
    run = 0.0
    for rank, i in enumerate(order):
        run = max(run, (len(ps) - rank) * ps[i])
        out[i] = min(1.0, run)
    return out


def t2b(arr_cls, arr_logE, arr_phi):
    """Per-arrangement means -> verdict. Class 0 is the reference, class 1 the second class."""
    res = {}
    ps = []
    for name, v in (('logE', arr_logE), ('phi', arr_phi)):
        d, se, t, p = welch(v[arr_cls == 0], v[arr_cls == 1])
        res[name] = (d, se, p)
        ps.append(p)
    hp = holm(np.array(ps))
    d, se, _ = res['logE']
    rel = math.expm1(d)
    lo, hi = math.expm1(d - 1.96 * se), math.expm1(d + 1.96 * se)
    if hp[0] < 0.01 and abs(rel) > 0.02:
        verdict = 'supported'
    elif lo > -0.01 and hi < 0.01:
        verdict = 'refuted'
    else:
        verdict = 'inconclusive'
    return dict(rel=rel, lo=lo, hi=hi, holm_p_E=hp[0], holm_p_phi=hp[1], phi_diff=res['phi'][0], verdict=verdict)


def poisson_ratio(X, y, offset, groups, col=1):
    beta, mu, H = tc.poisson_irls(X, y, offset)
    se = tc.cluster_se(X, y, mu, H, groups)
    b, s = beta[col], se[col]
    return math.exp(b), math.exp(b - 1.96 * s), math.exp(b + 1.96 * s)


def verdict_ratio(r, lo, hi):
    if lo <= 1 <= hi and abs(r - 1) < 0.01:
        return 'supported'
    if (lo > 1 or hi < 1) and r > 1.02:
        return 'refuted'
    return 'inconclusive'


def digitize(x, edges):
    return np.clip(np.digitize(x, edges[1:-1]), 0, len(edges) - 2)


def analyse(cls_trap, arr_trap, N_trap, Z_trap, v_trap, v_E, v_phi, v_cap, edges, arr_of_trap_cls):
    """cls_trap, arr_trap, N_trap, Z_trap: per trap; v_*: per visit (v_trap indexes the trap table).
    edges = (E edges, phi edges). Returns the T2b and T2c results."""
    nT = len(cls_trap)
    out = {}
    # ---- T2b: per-arrangement means
    arrs, inv = np.unique(arr_trap[v_trap], return_inverse=True)
    cnt = np.bincount(inv)
    # E is the energy above the rest point and is <= 0 for a visit that opens below it (about 6 % of the visits):
    # the log is taken over the visits with E > 0 (a deviation from the nominal analysis), and the
    # plain mean of E over all visits is reported as a sensitivity check.
    pos = v_E > 0
    cpos = np.maximum(np.bincount(inv, pos.astype(float)), 1)
    mE = np.bincount(inv, np.where(pos, np.log(np.where(pos, v_E, 1.0)), 0.0)) / cpos
    mphi = np.bincount(inv, v_phi) / cnt
    acls = np.zeros(len(arrs))
    acls[inv] = cls_trap[v_trap]
    out['t2b'] = t2b(acls, mE, mphi)
    out['t2b']['frac_nonpos'] = 1.0 - pos.mean()
    meanE = np.bincount(inv, v_E) / cnt
    d, se, _, _ = welch(meanE[acls == 0], meanE[acls == 1])
    out['t2b']['rel_mean'] = (d / meanE[acls == 0].mean(), (d - 1.96 * se) / meanE[acls == 0].mean(), (d + 1.96 * se) / meanE[acls == 0].mean())
    # ---- visits and captures per trap
    V = np.bincount(v_trap, minlength=nT).astype(float)
    C = np.bincount(v_trap, v_cap, minlength=nT).astype(float)
    ok = V > 0
    X0 = np.column_stack([np.ones(nT), cls_trap, Z_trap])[ok]
    g0 = arr_trap[ok]
    r_cap = poisson_ratio(X0, C[ok], np.log(V[ok]), g0)                   # captures per visit (M0)
    r_vis = poisson_ratio(X0, V[ok], np.log(N_trap[ok]), g0)              # visits per grain
    r_tot = poisson_ratio(X0, C[ok], np.log(N_trap[ok]), g0)              # captures per grain
    out['decomposition'] = dict(total=r_tot, visits=r_vis, per_visit=r_cap)
    # ---- M1: aggregate by (trap, E bin, phi bin)
    eb, pb = digitize(v_E, edges[0]), digitize(v_phi, edges[1])
    cell = (v_trap * E_BINS + eb) * PHI_BINS + pb
    uc, ci = np.unique(cell, return_inverse=True)
    Vc = np.bincount(ci).astype(float)
    Cc = np.bincount(ci, v_cap)
    t = uc // (E_BINS * PHI_BINS)
    e = (uc // PHI_BINS) % E_BINS
    p = uc % PHI_BINS
    Dm = np.column_stack([(e == j).astype(float) for j in range(1, E_BINS)] + [(p == j).astype(float) for j in range(1, PHI_BINS)])
    X1 = np.column_stack([np.ones(len(uc)), cls_trap[t], Z_trap[t], Dm])
    r1 = poisson_ratio(X1, Cc, np.log(Vc), arr_trap[t])
    r0 = poisson_ratio(np.column_stack([np.ones(len(uc)), cls_trap[t], Z_trap[t]]), Cc, np.log(Vc), arr_trap[t])
    out['t2c'] = dict(M0=r0, M1=r1, verdict=verdict_ratio(*r1))
    return out


def quantile_edges(E, phi):
    qe = np.quantile(E, np.linspace(0, 1, E_BINS + 1))
    qp = np.quantile(phi, np.linspace(0, 1, PHI_BINS + 1))
    qe[0], qe[-1], qp[0], qp[-1] = -np.inf, np.inf, -np.inf, np.inf
    return qe, qp


def report(res, title):
    b, c, d = res['t2b'], res['t2c'], res['decomposition']
    f = lambda r: f'{r[0]:.4f} [{r[1]:.4f}, {r[2]:.4f}]'
    return '\n'.join([
        f'# {title}',
        f'T2b relative difference of E (second class over first): {b["rel"]:+.4f} [{b["lo"]:+.4f}, {b["hi"]:+.4f}], '
        f'Holm p(E) {b["holm_p_E"]:.3g}, p(phi) {b["holm_p_phi"]:.3g}, mean phi difference {b["phi_diff"]:+.4f}  -> {b["verdict"]}',
        f'T2b (log E over the {100 * (1 - b["frac_nonpos"]):.1f} % of visits with E > 0; sensitivity: relative difference of the mean E over all visits '
        f'{b["rel_mean"][0]:+.4f} [{b["rel_mean"][1]:+.4f}, {b["rel_mean"][2]:+.4f}])',
        f'T2c class ratio M0 (trap variables) {f(c["M0"])}',
        f'T2c class ratio M1 (+ arrival bins)  {f(c["M1"])}  -> {c["verdict"]}',
        f'decomposition: captures/grain {f(d["total"])} = visits/grain {f(d["visits"])} x captures/visit {f(d["per_visit"])} (each fitted)',
    ]) + '\n'


# ----------------------------------------------------------------------------- self test

def synthetic(seed, energy_effect, capture_effect, n_arr=100, traps_per=30, visits_per=3000):
    rng = np.random.default_rng(seed)
    cls_trap, arr_trap, N_trap, Z = [], [], [], []
    for a in range(n_arr):
        c = a % 2
        for _ in range(traps_per):
            cls_trap.append(c)
            arr_trap.append(a)
            N_trap.append(2000.0)
            Z.append(rng.normal())
    cls_trap, arr_trap, N_trap, Z = (np.array(x, dtype=float) for x in (cls_trap, arr_trap, N_trap, Z))
    arr_trap = arr_trap.astype(int)
    nT = len(cls_trap)
    v_trap = rng.integers(0, nT, nT * visits_per // traps_per)   # visits_per per arrangement-trap group
    c = cls_trap[v_trap]
    arr_shift = rng.normal(0, 0.01, n_arr)[arr_trap[v_trap]]
    E = np.exp(rng.normal(0.0, 0.5, len(v_trap)) + arr_shift - energy_effect * c)   # second class arrives slower
    phi = rng.uniform(0, 90, len(v_trap))
    logit = -3.0 - 1.2 * np.log(E) + 0.3 * Z[v_trap] + capture_effect * c
    cap = (rng.random(len(v_trap)) < np.minimum(0.9, np.exp(logit))).astype(float)
    return cls_trap, arr_trap, N_trap, Z[:, None], v_trap, E, phi, cap


def selftest():
    bad = 0

    def check(ok, what):
        nonlocal bad
        print(('  ok   ' if ok else '  FAIL ') + what)
        bad += not ok

    # Eight bins do not remove all of a strong dependence on E, so for an effect that acts through E the test
    # checks that the bins take most of the excess away, not that they take all of it.
    for name, ee, ce in (('class acts only through the arrival energy', 0.08, 0.0),
                         ('class acts only on the capture', 0.0, 0.15),
                         ('no class effect', 0.0, 0.0)):
        d = synthetic(7, ee, ce)
        edges = quantile_edges(d[5], d[6])
        res = analyse(*d, edges, None)
        print(report(res, name), end='')
        b, (m0, m1) = res['t2b'], (res['t2c']['M0'], res['t2c']['M1'])
        if name.startswith('class acts only through'):
            check(b['verdict'] == 'supported', f'{name}: T2b supported')
            check(m0[0] > 1.05 and (m1[0] - 1) < 0.5 * (m0[0] - 1), f'{name}: arrival bins remove over half of the excess ({m0[0]:.3f} -> {m1[0]:.3f})')
        elif name.startswith('class acts only on'):
            check(b['verdict'] == 'refuted', f'{name}: T2b refuted')
            check(res['t2c']['verdict'] == 'refuted' and abs(m1[0] - m0[0]) < 0.03, f'{name}: T2c refuted, M1 equals M0 ({m0[0]:.3f}, {m1[0]:.3f})')
        else:
            check(b['verdict'] == 'refuted', f'{name}: T2b refuted')
            check(m1[1] <= 1 <= m1[2] and res['t2c']['verdict'] != 'refuted', f'{name}: T2c not refuted, interval contains 1')
    if bad:
        sys.exit(f'selftest: {bad} failure(s)')
    print('selftest ok')


# ----------------------------------------------------------------------------- real data

def read_traps(path):
    head, sites, rows = {}, [], []
    for line in open(path):
        if line.startswith('# site '):
            _, _, i, x, y = line.split()
            sites.append((float(x), float(y)))
        elif line.startswith('# ') and ':' in line:
            k, v = line[2:].split(':', 1)
            head[k.strip()] = v.strip()
        elif not line.startswith('#'):
            rows.append(line.split())
    a = np.array(rows, dtype=float).reshape(-1, 9)
    return head, np.array(sites), a


def load(args):
    import barrier_capture as bc
    A, B = 'stealthy', 'fluid'
    obs = [f for f in sorted(Path(args.arrays).glob('*/rho0.2/*/*.obs')) if f.parent.name in (A, B)]
    bars = bc.barriers(args.p2d, obs)
    sites = tc.read_sites(args.sites)
    by_arr = {}
    for a in np.unique(sites['arr']):
        by_arr[a] = np.nonzero(sites['arr'] == a)[0]
    cls_t, arr_t, N_t, Zrows, v_trap, v_E, v_phi, v_cap, arr_names = [], [], [], [], [], [], [], [], {}
    trap_base = 0
    desc = {k: sites[k] for k in ('margin', 'gap', 'clear') + tuple(tc.ENV) + tuple(tc.TRAPS)}
    for d in args.runs:
        for tf in sorted(Path(d).glob('*/traps.dat')):
            head, st, a = read_traps(tf)
            sha = head['obstacle_sha256_body'][:16]
            if sha not in by_arr or sha not in bars:
                continue
            idx = by_arr[sha]
            cls = 0 if sites['class'][idx[0]] == A else 1
            Lx = sites['Lx'][idx[0]]
            bb = float(head['band_bottom'])
            B_ = bars[sha]
            rows_for_site = []
            for (x, y) in st:
                yf = y - bb
                dx = np.abs(sites['x'][idx] - x)
                dx = np.minimum(dx, Lx - dx)
                k = np.argmin(np.hypot(dx, sites['y'][idx] - yf))
                dxb = np.abs(B_[:, 0] - x)
                dxb = np.minimum(dxb, Lx - dxb)
                kb = np.argmin(np.hypot(dxb, B_[:, 1] - yf))
                rows_for_site.append((idx[k], B_[kb, 2]))
            n = int(head['n_grains'])
            for s, (si, bar) in enumerate(rows_for_site):
                cls_t.append(cls)
                arr_t.append(sha)
                N_t.append(n)
                Zrows.append([desc[k][si] for k in desc] + [bar])
            sel = a[:, 1].astype(int)
            v_trap.append(sel + trap_base)
            vx, vy, dy = a[:, 5], a[:, 6], a[:, 4]
            v_E.append(0.5 * (vx ** 2 + vy ** 2) + dy)
            v_phi.append(np.degrees(np.abs(np.arctan2(vx, -vy))))
            v_cap.append(a[:, 8])
            trap_base += len(st)
    arr_t = np.array(arr_t)
    return (np.array(cls_t, float), arr_t, np.array(N_t, float), np.array(Zrows, float),
            np.concatenate(v_trap), np.concatenate(v_E), np.concatenate(v_phi), np.concatenate(v_cap))


def by_arrival(v_cls, v_arr, E, phi, cap, edges, half):
    """Captures per visit of each class per bin of E and of phi (bins fixed beforehand: quantiles of the dev half), with
    95 % intervals cluster-robust by arrangement; descriptive, not part of the preregistered tests."""
    lines = [f'# arrival.py half={half}: captures per visit per arrival bin and class (descriptive; bins = quantiles of the dev half)',
             '# E = |v|^2/2 + dy on entry (m g d); phi = angle of the velocity from the downward vertical (degrees)',
             '# columns: variable bin lo hi median visits_stealthy visits_fluid | p_stealthy lo hi | p_fluid lo hi | ratio lo hi']
    for name, x, ed in (('E', E, edges[0]), ('phi', phi, edges[1])):
        k = digitize(x, ed)
        for j in range(len(ed) - 1):
            m = k == j
            key = np.char.add(v_arr[m].astype(str), v_cls[m].astype(int).astype(str))
            u, inv = np.unique(key, return_inverse=True)
            y = np.bincount(inv, cap[m])
            n = np.bincount(inv).astype(float)
            c = np.array([int(t[-1]) for t in u], float)
            g = np.array([t[:-1] for t in u])
            (pa, pal, pah), (pb, pbl, pbh), (r, rl, rh) = tc.class_rates(y, n, c, g)
            na, nb = int(n[c == 0].sum()), int(n[c == 1].sum())
            lines.append(f'{name} {j} {ed[j]:.4g} {ed[j + 1]:.4g} {np.median(x[m]):.4g} {na} {nb} | {pa:.5g} {pal:.5g} {pah:.5g} | '
                         f'{pb:.5g} {pbl:.5g} {pbh:.5g} | {r:.4f} {rl:.4f} {rh:.4f}')
    return '\n'.join(lines) + '\n'


def design(Z, bar_edges):
    """Dummies of margin, gap, clear and the barrier, standardized environment and neighbour counts."""
    names = ['margin', 'gap', 'clear'] + list(tc.ENV) + list(tc.TRAPS)
    col = {n: i for i, n in enumerate(names)}
    parts = [tc.dummies(Z[:, col['margin']], tc.MARGIN_BINS), tc.dummies(Z[:, col['gap']], tc.GAP_BINS),
             tc.dummies(np.minimum(Z[:, col['clear']], 1e8), tc.CLEAR_BINS)]
    for n in tc.ENV + tc.TRAPS:
        v = Z[:, col[n]]
        parts.append(((v - v.mean()) / v.std())[:, None])
    parts.append(tc.dummies(Z[:, -1], bar_edges))
    return np.column_stack(parts)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--runs', nargs='+')
    ap.add_argument('--arrays')
    ap.add_argument('--sites')
    ap.add_argument('--p2d', default=str(P2D), help='persistence2D executable (scripts/setup_external.sh; default: $P2D)')
    ap.add_argument('--half', default='all', choices=['dev', 'confirm', 'all'])
    ap.add_argument('--output')
    ap.add_argument('--by-arrival', help='write the captures per visit per E bin and per phi bin and class here (descriptive)')
    ap.add_argument('--selftest', action='store_true')
    args = ap.parse_args()
    if args.selftest:
        selftest()
        return
    import barrier_capture as bc
    cls_t, arr_t, N_t, Z, v_trap, v_E, v_phi, v_cap = load(args)
    parity = np.array([int(a[0], 16) % 2 for a in arr_t])
    # bin edges from the dev half
    dev_visit = parity[v_trap] == 0
    edges = quantile_edges(v_E[dev_visit], v_phi[dev_visit])
    keep_t = np.ones(len(cls_t), bool) if args.half == 'all' else parity == (0 if args.half == 'dev' else 1)
    remap = -np.ones(len(cls_t), int)
    remap[keep_t] = np.arange(keep_t.sum())
    kv = keep_t[v_trap]
    X = design(Z, bc.BARRIER_BINS)[keep_t]
    res = analyse(cls_t[keep_t], np.unique(arr_t[keep_t], return_inverse=True)[1], N_t[keep_t], X,
                  remap[v_trap[kv]], v_E[kv], v_phi[kv], v_cap[kv], edges, None)
    text = report(res, f'arrival.py half={args.half}: traps {keep_t.sum()}, visits {kv.sum()}, '
                       f'captures {int(v_cap[kv].sum())}, arrangements {len(np.unique(arr_t[keep_t]))}')
    if args.output:
        Path(args.output).write_text(text)
    if args.by_arrival:
        v_arr = arr_t[v_trap[kv]]
        Path(args.by_arrival).write_text(by_arrival(cls_t[v_trap[kv]], v_arr, v_E[kv], v_phi[kv], v_cap[kv], edges, args.half))
    sys.stdout.write(text)


if __name__ == '__main__':
    main()
