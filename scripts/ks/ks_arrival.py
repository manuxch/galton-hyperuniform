#!/usr/bin/env python3
"""Descriptive: do the grains of the stealthy pattern and of the matched fluid arrive at the V traps with the
same distribution of energy E and angle phi?

    ks_arrival.py [--runs runs/t2_arrival/runs] [--outdir data/ks] [--cache FILE.npz]

Data: the per-visit records of stage T2 (traps.dat of each of the 800 runs = 200 arrangements x 4 seeds, L_x/a = 80,
rho_O = 0.2, 100 stealthy chi = 0.3 and 100 fluid arrangements; 1000 grains per run). A visit is a grain entering the disc of
radius 1.5 d around the rest point of a V trap; E = |v|^2/2 + dy (energy above the rest point, m = g = d = 1) and phi = angle
of the velocity from the downward vertical (degrees), exactly as scripts/t2/arrival.py. The visits of the four seeds of
one arrangement are pooled. The unit of resampling is the ARRANGEMENT (visits of one arrangement are not independent).
The Welch test of arrival.py (comparison T2b) is evaluated here from its formula.

Controls (must reproduce data/t2/arrival_{dev,confirm}.txt): per-arrangement mean of log E (visits with E > 0) and of
phi, Welch test fluid - stealthy, relative difference of E with its interval, mean phi difference; the dev (92 arrangements,
first hex digit of sha256_body even) and confirm (108, odd) halves.
Tests (all 200 arrangements, and each half): (i) the statistics of arrival.py (Welch t of the per-arrangement means of log E and phi) with the
p of the permutation of the class between arrangements; (ii) KS of E and of phi on the pooled visits, evaluated on a grid of
20000 pooled quantiles (D_grid <= exact D; the exact D of the observation is also given), p by permutation (20000, seed 20261207);
(iii) joint distribution of (E, phi): a 2D KS on a 40 x 40 grid of pooled quantiles, taking the four quadrants at every grid point
(Fasano-Franceschini style, with the grid in place of the data points), and a chi^2 of homogeneity of the 10 x 10 pooled-quantile
cells; both by the same permutation. Reference scale: D between random halves of one class (50 + 50 arrangements) times
sqrt(n_eff_half / n_eff_full) = 1/sqrt(2).
"""
import argparse
import math
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hgpaths import DATA, RUNS  # noqa: E402
import permks  # noqa: E402
import permvec as pv  # noqa: E402

NPERM = 20000
NHALF = 10000
SEED = 20261207
NEDGE = 20000      # grid of the 1D KS
NG2 = 40           # grid of the 2D KS
NC = 10            # chi^2 cells per variable


def load_visits(runs_dir):
    """E, phi, arrangement index (into `shas`), class (0 stealthy, 1 fluid) per visit; shas; class per arrangement."""
    files = sorted(Path(runs_dir).glob('*/traps.dat'))
    shas, cls_of, Es, Ps, As = {}, {}, [], [], []
    for f in files:
        sha = None
        for line in open(f):
            if line.startswith('# obstacle_sha256_body:'):
                sha = line.split(':', 1)[1].strip()
            if not line.startswith('#'):
                break
        c = 0 if f.parent.name.startswith('stealthy') else 1
        assert f.parent.name.startswith(('stealthy', 'fluid')), f
        if sha not in shas:
            shas[sha] = len(shas)
            cls_of[sha] = c
        assert cls_of[sha] == c
        a = np.loadtxt(f, comments='#', ndmin=2)
        vx, vy, dy = a[:, 5], a[:, 6], a[:, 4]
        Es.append(0.5 * (vx ** 2 + vy ** 2) + dy)
        Ps.append(np.degrees(np.abs(np.arctan2(vx, -vy))))
        As.append(np.full(len(a), shas[sha]))
    names = sorted(shas, key=shas.get)
    return (np.concatenate(Es), np.concatenate(Ps), np.concatenate(As), np.array([cls_of[s] for s in names]), names, files)


def holm(ps):
    o = np.argsort(ps)
    res = np.empty(len(ps))
    run = 0.0
    for rank, i in enumerate(o):
        run = max(run, (len(ps) - rank) * ps[i])
        res[i] = min(1.0, run)
    return res


def welch_t2b(mE, mP, cls):
    """The T2b statistic: Welch of the per-arrangement means (fluid - stealthy), as arrival.t2b (normal tail)."""
    res = {}
    ps = []
    for name, v in (('logE', mE), ('phi', mP)):
        a, b = v[cls == 0], v[cls == 1]
        va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
        se = math.sqrt(va + vb)
        d = b.mean() - a.mean()
        t = d / se
        res[name] = (d, se, t, math.erfc(abs(t) / math.sqrt(2)))
        ps.append(res[name][3])
    hp = holm(np.array(ps))
    d, se = res['logE'][:2]
    return dict(rel=math.expm1(d), lo=math.expm1(d - 1.96 * se), hi=math.expm1(d + 1.96 * se), holm_E=hp[0], holm_phi=hp[1],
                phi_diff=res['phi'][0], t_E=res['logE'][2], t_phi=res['phi'][2])


def read_published(path):
    t = Path(path).read_text().splitlines()
    m = re.search(r'E \(second class over first\): ([+-]\d\.\d+) \[([+-]\d\.\d+), ([+-]\d\.\d+)\], Holm p\(E\) (\S+), p\(phi\) (\S+), mean phi difference ([+-]\d\.\d+)', t[1])
    return dict(rel=float(m[1]), lo=float(m[2]), hi=float(m[3]), holm_E=float(m[4].rstrip(',')), holm_phi=float(m[5].rstrip(',')), phi_diff=float(m[6]))


def arr_means(E, P, A, n_arr):
    pos = E > 0
    cnt = np.bincount(A, minlength=n_arr).astype(float)
    cpos = np.maximum(np.bincount(A, pos.astype(float), minlength=n_arr), 1)
    mE = np.bincount(A, np.where(pos, np.log(np.where(pos, E, 1.0)), 0.0), minlength=n_arr) / cpos
    mP = np.bincount(A, P, minlength=n_arr) / cnt
    return mE, mP, cnt


def neff(nA, nB):
    return 1.0 / (1.0 / nA + 1.0 / nB)


def grid_counts_2d(E, P, A, n_arr, eE, eP):
    """Cumulative counts at the finite edges: F2 (n_arr, nE, nP), FE (n_arr, nE), FP (n_arr, nP)."""
    iE = np.searchsorted(eE, E, side='left')     # x <= edge[j]  <=>  i <= j
    iP = np.searchsorted(eP, P, side='left')
    nE, nP = len(eE) + 1, len(eP) + 1
    H = np.bincount((A * nE + iE) * nP + iP, minlength=n_arr * nE * nP).reshape(n_arr, nE, nP).astype(np.int64)
    F2 = H.cumsum(1).cumsum(2)[:, :-1, :-1]
    FE = H.sum(2).cumsum(1)[:, :-1]
    FP = H.sum(1).cumsum(1)[:, :-1]
    return H, F2, FE, FP


def d2_stat(F2, FE, FP, n_per_arr, L, chunk=500):
    """Four-quadrant 2D KS on the grid, for every labelling (rows of L)."""
    n_arr, nE, nP = F2.shape
    F2f = F2.reshape(n_arr, -1).astype(float)
    FEf, FPf = FE.astype(float), FP.astype(float)
    out = np.empty(len(L))
    for s in range(0, len(L), chunk):
        Lc = L[s:s + chunk]
        nB = Lc @ n_per_arr
        nA = n_per_arr.sum() - nB
        W = np.where(Lc, -1.0 / nB[:, None], 1.0 / nA[:, None])
        d2 = (W @ F2f).reshape(len(Lc), nE, nP)
        dE = (W @ FEf)[:, :, None]
        dP = (W @ FPf)[:, None, :]
        m = np.maximum.reduce([np.abs(d2), np.abs(dP - d2), np.abs(dE - d2), np.abs(d2 - dE - dP)])
        out[s:s + chunk] = m.reshape(len(Lc), -1).max(1)
    return out


def quantile_edges(x, n):
    return np.unique(np.quantile(x, np.linspace(0, 1, n + 1)[1:-1]))


def analyse(E, P, A, cls, sel, out, tag, rng_seed):
    """All the tests on the arrangements `sel` (bool over arrangements)."""
    idx = np.nonzero(sel)[0]
    remap = -np.ones(len(sel), int)
    remap[idx] = np.arange(len(idx))
    keep = sel[A]
    Ek, Pk, Ak = E[keep], P[keep], remap[A[keep]]
    c = cls[idx]
    n = len(idx)
    nB = int(c.sum())
    label = c.astype(bool)
    npa = np.bincount(Ak, minlength=n).astype(float)
    out.append(f'## {tag}: {n - nB} stealthy + {nB} fluid arrangements; visits {int(npa[~label].sum())} stealthy, {int(npa[label].sum())} fluid')
    rng = np.random.default_rng(rng_seed)
    Lp = pv.label_perms(n, nB, NPERM, rng)
    # ---- (i) T2b means with permutation
    mE, mP, _ = arr_means(Ek, Pk, Ak, n)
    X = np.c_[mE, mP]
    t_obs = pv.t_matrix(X, label[None, :], welch=True)[0]
    Tn = np.abs(pv.t_matrix(X, Lp, welch=True))
    w = welch_t2b(mE, mP, c)
    out.append(f'T2b statistics: relative difference of E (fluid/stealthy - 1) {w["rel"]:+.4f} [{w["lo"]:+.4f}, {w["hi"]:+.4f}]; Welch t(log E) = {t_obs[0]:+.2f}, t(phi) = {t_obs[1]:+.2f}; '
               f'mean phi difference {w["phi_diff"]:+.4f} deg; Holm p (normal tail) E {w["holm_E"]:.3g}, phi {w["holm_phi"]:.3g}')
    for j, name in enumerate(('log E', 'phi')):
        p = pv.p_random(abs(t_obs[j]), Tn[:, j])
        out.append(f'  permutation of the class between arrangements, per-arrangement mean of {name}: |t| = {abs(t_obs[j]):.2f}; p = {pv.fmt_p(p, NPERM)}; null |t| 95th pct {np.quantile(Tn[:, j], 0.95):.2f}, max {Tn[:, j].max():.2f}')
    # ---- (ii) 1D KS on the grid, exact D of the observation
    res = {}
    for name, v in (('E', Ek), ('phi', Pk)):
        edges = quantile_edges(v, NEDGE)
        Cn = pv.binned_cdf([v[Ak == i] for i in range(n)], edges)
        d_obs = pv.grid_ks(Cn, npa, label[None, :])[0]
        d_null = pv.grid_ks(Cn, npa, Lp)
        exact = permks.KS(v, Ak, n).stat(label)
        p = pv.p_random(d_obs, d_null)
        FA = Cn[~label].sum(0) / npa[~label].sum()
        FB = Cn[label].sum(0) / npa[label].sum()
        j = int(np.argmax(np.abs(FA - FB)))
        # halves of one class
        hs = {}
        for cname, cm in (('stealthy', ~label), ('fluid', label)):
            k = np.nonzero(cm)[0]
            nh = len(k) // 2
            Lh = pv.label_perms(len(k), nh, NHALF, np.random.default_rng(rng_seed + 11 + len(cname)))
            h = pv.grid_ks(Cn[k], npa[k], Lh)
            f = math.sqrt(neff(nh, len(k) - nh) / neff(n - nB, nB))
            hs[cname] = (h, f)
        out.append(f'KS of {name} (pooled visits): D_grid = {d_obs:.5f} (exact D = {exact:.5f}); p = {pv.fmt_p(p, NPERM)}; null D: median {np.median(d_null):.5f}, 95th pct {np.quantile(d_null, 0.95):.5f}, '
                   f'99th pct {np.quantile(d_null, 0.99):.5f}, max {d_null.max():.5f}; D attained at {name} = {edges[j]:.4f} (F_stealthy - F_fluid = {FA[j] - FB[j]:+.5f}); '
                   f'F_stealthy - F_fluid is positive on {np.mean(FA - FB > 0):.2f} of the grid')
        for cname, (h, f) in hs.items():
            nh_c = int((~label).sum() if cname == 'stealthy' else label.sum())
            out.append(f'  halves of {cname} ({nh_c // 2} + {nh_c - nh_c // 2}): raw median {np.median(h):.5f}, scaled by {f:.3f}: median {np.median(h) * f:.5f}, 95th pct {np.quantile(h, 0.95) * f:.5f}, '
                       f'ratio median(raw)/median(null) = {np.median(h) / np.median(d_null):.2f} (expected {1 / f:.2f}); share of splits with scaled D >= D_obs: {np.mean(h * f >= d_obs):.4f}')
        res[name] = dict(d_obs=d_obs, d_null=d_null, exact=exact, edges=edges, FA=FA, FB=FB,
                         hs=hs['stealthy'][0], hf=hs['fluid'][0])
    # ---- (iii) joint
    eE, eP = quantile_edges(Ek, NG2), quantile_edges(Pk, NG2)
    H, F2, FE, FP = grid_counts_2d(Ek, Pk, Ak, n, eE, eP)
    d2_obs = d2_stat(F2, FE, FP, npa, label[None, :])[0]
    d2_null = d2_stat(F2, FE, FP, npa, Lp)
    p2 = pv.p_random(d2_obs, d2_null)
    out.append(f'2D KS of (E, phi) on a {len(eE)} x {len(eP)} grid, four quadrants: D2 = {d2_obs:.5f}; p = {pv.fmt_p(p2, NPERM)}; null D2: median {np.median(d2_null):.5f}, 95th pct {np.quantile(d2_null, 0.95):.5f}, max {d2_null.max():.5f}')
    cE, cP = quantile_edges(Ek, NC), quantile_edges(Pk, NC)
    iE, iP = np.searchsorted(cE, Ek, side='left'), np.searchsorted(cP, Pk, side='left')
    nbE, nbP = len(cE) + 1, len(cP) + 1
    cnt = np.bincount((Ak * nbE + iE) * nbP + iP, minlength=n * nbE * nbP).reshape(n, -1)
    x_obs, x_null, px = permks.chi2_perm(cnt, label, None, NPERM, np.random.default_rng(rng_seed + 3))
    out.append(f'chi^2 of homogeneity of the {nbE} x {nbP} pooled-quantile cells: chi2 = {x_obs:.0f} ({int((cnt.sum(0) > 0).sum()) - 1} dof nominal; null by permutation: median {np.median(x_null):.0f}, 95th pct {np.quantile(x_null, 0.95):.0f}, '
               f'max {x_null.max():.0f}); p = {pv.fmt_p(px, NPERM)}')
    res['joint'] = dict(d2_obs=d2_obs, d2_null=d2_null, x_obs=x_obs, x_null=x_null)
    res['means'] = dict(t_obs=t_obs, t_null=Tn)
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--runs', default=str(RUNS / 't2_arrival/runs'))
    ap.add_argument('--outdir', default=str(DATA / 'ks'))
    ap.add_argument('--cache', default=None, help='npz with the visits (scratch only; written if missing)')
    args = ap.parse_args()
    if args.cache and Path(args.cache).exists():
        z = np.load(args.cache, allow_pickle=True)
        E, P, A, cls, names = z['E'], z['P'], z['A'], z['cls'], list(z['names'])
        files = sorted(Path(args.runs).glob('*/traps.dat'))
    else:
        E, P, A, cls, names, files = load_visits(args.runs)
        if args.cache:
            np.savez(args.cache, E=E, P=P, A=A, cls=cls, names=np.array(names))
    n_arr = len(names)
    npa = np.bincount(A, minlength=n_arr).astype(float)
    parity = np.array([int(s[0], 16) % 2 for s in names])
    out = ['# ks_arrival.py: descriptive. Arrival energy E and angle phi at the V traps, stealthy chi=0.3 vs matched fluid, '
           'rho_O=0.2, L_x/a=80, T2 per-visit records',
           f'# arrangements {int((cls == 0).sum())} stealthy + {int((cls == 1).sum())} fluid (dev half {int((parity == 0).sum())}, confirm half {int((parity == 1).sum())}); '
           f'visits {len(E)}; fraction with E<=0: {np.mean(E <= 0):.4f}; permutations {NPERM} (seed {SEED}), half-splits {NHALF}']
    out += pv.provenance([__file__, pv.__file__, permks.__file__],
                         [f'inputs: sha256 of the list of the {len(files)} traps.dat files {pv.sha_of_files(files)} (runs {args.runs})'])
    out.append(f'# Monte Carlo standard error of a permutation p: sqrt(p(1-p)/{NPERM}); a p with no permutation reaching the observed value is reported as < 1/{NPERM + 1}')
    # ---- control: T2b on the two halves
    out.append('## control: T2b statistic (per-arrangement means, Welch) on the dev and confirm halves, against data/t2/arrival_{dev,confirm}.txt')
    ok_all = True
    for half, par in (('dev', 0), ('confirm', 1)):
        sel = parity == par
        keep = sel[A]
        remap = -np.ones(n_arr, int)
        remap[np.nonzero(sel)[0]] = np.arange(sel.sum())
        mE, mP, _ = arr_means(E[keep], P[keep], remap[A[keep]], int(sel.sum()))
        w = welch_t2b(mE, mP, cls[sel])
        pub = read_published(DATA / 't2' / f'arrival_{half}.txt')
        ok = (abs(w['rel'] - pub['rel']) < 6e-5 and abs(w['lo'] - pub['lo']) < 6e-5 and abs(w['hi'] - pub['hi']) < 6e-5 and abs(w['phi_diff'] - pub['phi_diff']) < 6e-5
              and abs(math.log10(w['holm_E']) - math.log10(pub['holm_E'])) < 0.01 and abs(math.log10(w['holm_phi']) - math.log10(pub['holm_phi'])) < 0.01)
        ok_all &= ok
        out.append(f'{half}: {int(sel.sum())} arrangements; relative difference of E {w["rel"]:+.4f} [{w["lo"]:+.4f}, {w["hi"]:+.4f}] (published {pub["rel"]:+.4f} [{pub["lo"]:+.4f}, {pub["hi"]:+.4f}]); '
                   f'Holm p(E) {w["holm_E"]:.3g} (published {pub["holm_E"]:.3g}), p(phi) {w["holm_phi"]:.3g} (published {pub["holm_phi"]:.3g}); phi difference {w["phi_diff"]:+.4f} (published {pub["phi_diff"]:+.4f}); reproduces: {ok}')
    if not ok_all:
        text = '\n'.join(out) + '\nCONTROL FAILED: the tests are not run.\n'
        print(text)
        sys.exit('control of the T2b statistic does not reproduce the published numbers')
    # ---- descriptive
    out.append('## descriptive: pooled visits per class, quantiles of E (m g d) and of phi (degrees)')
    qs = [0.05, 0.25, 0.5, 0.75, 0.95]
    for name, v in (('E', E), ('phi', P)):
        for c, cn in ((0, 'stealthy'), (1, 'fluid')):
            m = (cls[A] == c)
            out.append(f'{name} {cn}: ' + ' '.join(f'q{int(100 * q)}={np.quantile(v[m], q):.4f}' for q in qs) + f' mean={v[m].mean():.4f}')
    # ---- tests
    allres = {}
    for tag, sel, seed in (('all 200 arrangements', np.ones(n_arr, bool), SEED), ('dev half', parity == 0, SEED + 100), ('confirm half', parity == 1, SEED + 200)):
        allres[tag] = analyse(E, P, A, cls, sel, out, tag, seed)
    text = '\n'.join(out) + '\n'
    (Path(args.outdir) / 'ks_arrival.txt').write_text(text)
    rows = ['# ks_arrival.py: observed statistic, 95th and 99th percentile of its permutation null, and p, per set of arrangements',
            '# columns: set statistic observed null95 null99 p']
    for tag, rs in allres.items():
        for key, lab_ in (('E', 'D_E'), ('phi', 'D_phi')):
            rows.append(f'{tag.replace(" ", "_")} {lab_} {rs[key]["d_obs"]:.6g} {np.quantile(rs[key]["d_null"], 0.95):.6g} {np.quantile(rs[key]["d_null"], 0.99):.6g} '
                        f'{pv.p_random(rs[key]["d_obs"], rs[key]["d_null"]):.6g}')
        j = rs['joint']
        rows.append(f'{tag.replace(" ", "_")} D2 {j["d2_obs"]:.6g} {np.quantile(j["d2_null"], 0.95):.6g} {np.quantile(j["d2_null"], 0.99):.6g} {pv.p_random(j["d2_obs"], j["d2_null"]):.6g}')
    (Path(args.outdir) / 'ks_arrival_summary.tsv').write_text('\n'.join(rows) + '\n')
    r = allres['all 200 arrangements']
    np.savez(Path(args.outdir) / 'ks_arrival_null.npz', d_E_obs=r['E']['d_obs'], d_E_null=r['E']['d_null'], d_phi_obs=r['phi']['d_obs'], d_phi_null=r['phi']['d_null'],
             halves_E_stealthy=r['E']['hs'], halves_E_fluid=r['E']['hf'], halves_phi_stealthy=r['phi']['hs'], halves_phi_fluid=r['phi']['hf'],
             d2_obs=r['joint']['d2_obs'], d2_null=r['joint']['d2_null'], t_obs=r['means']['t_obs'])
    for name in ('E', 'phi'):
        ed = r[name]['edges']
        sub = np.unique(np.linspace(0, len(ed) - 1, 1001).astype(int))
        np.savetxt(Path(args.outdir) / f'ks_arrival_ecdf_{name}.tsv', np.c_[ed[sub], r[name]['FA'][sub], r[name]['FB'][sub]], fmt='%.7g', delimiter='\t',
                   header=f'ks_arrival.py: ECDF of {name} at the visits of the 200 arrangements (pooled), 1001 of the {len(ed)} grid points\ncolumns: {name} F_stealthy F_fluid')
    print(text)


if __name__ == '__main__':
    main()
