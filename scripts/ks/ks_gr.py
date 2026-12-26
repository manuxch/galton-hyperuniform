#!/usr/bin/env python3
"""Descriptive: is the g(r) of the matched fluid that of the stealthy pattern, pattern by pattern?

    ks_gr.py [--arrays runs/arrays] [--outdir data/ks]

IMPORTANT for the reading: the fluid potential was fitted so that the g(r) of the fluid reproduces the mean g(r) of eight
stealthy patterns for r < 3a (iterative Boltzmann inversion + inverse Monte Carlo). The test on r < 3a therefore checks the
QUALITY OF THE FIT (and its transfer to other boxes and patterns); it is not an independent hypothesis. The part r > 3a is
not constrained by the fit.

Data: g(r) of every pattern, from the array_stats outputs (bins of a/50, torus), for three sets: fc (fluid_control, 8 + 12,
the reference of the fit), t1_0.2 and t1_0.1 (T1, 30 + 30, production boxes). Unit: the pattern. Statistic: per bin, the
two-sample Welch t of (mean g of fluid - mean g of stealthy), each class with its own between-pattern variance
(so the studentised permutation test does not rely on equal variances; the fluid is not hyperuniform and has larger
fluctuations); then T_chi = sum over bins of t^2 and T_max = max |t|, over (i) r < 3a (fit range) and (ii) 3a < r <= 5a, and
over five shells for description. The covariance between bins (g(r) of a pattern is smooth, neighbouring bins are strongly
correlated) is not modelled: the whole vector statistic is recomputed for every permutation of the class label between
patterns, so the null distribution of T_chi has its own scale (printed, with an effective number of independent bins).
p value: fc, exact enumeration of the C(20, 12) = 125970 labellings; T1, 20000 random permutations (seed 20261205); fc is
also run with 20000 random permutations as a check. Bins entirely empty (hard core) are dropped.
Reference scale: same statistic between two random halves of one class (n//2 against n//2 patterns; the studentised statistic
needs no sqrt(2) factor, but for small halves the t distribution has heavier tails: the ratio of the median to the null
median is printed). Also, as a control of what the supplement states, the relative difference of mean g in two windows
(0.8-1.2 a and 1.3-1.7 a) with a bootstrap over patterns.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hgpaths import DATA, RUNS  # noqa: E402
import arrdata as ad  # noqa: E402
import permvec as pv  # noqa: E402

NPERM = 20000
NHALF = 10000
SEED = 20261205
SHELLS = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5)]      # in units of a


def load_g(files):
    G, pairs, r, a, heads = [], [], None, None, []
    for sp, _ in files:
        h, b = ad.read_stats(sp)
        g = b['pair_correlation']
        if r is None:
            r, a = g[:, 0], float(h['a'])
        assert np.allclose(g[:, 0], r)
        G.append(g[:, 1])
        pairs.append(g[:, 2])
        heads.append(h)
    return np.array(G), np.array(pairs), r, a, heads


def window_ratio(GA, GB, r, lo, hi, rng, nboot=4000):
    m = (r >= lo) & (r < hi)
    ma, mb = GA[:, m].mean(1), GB[:, m].mean(1)
    est = mb.mean() / ma.mean() - 1
    bs = [rng.choice(mb, len(mb)).mean() / rng.choice(ma, len(ma)).mean() - 1 for _ in range(nboot)]
    return est, np.quantile(bs, [0.025, 0.975]), int(m.sum())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--arrays', default=str(RUNS / 'arrays'))
    ap.add_argument('--outdir', default=str(DATA / 'ks'))
    args = ap.parse_args()
    allsets = ad.sets(args.arrays)
    for tag, (fa, fb) in allsets.items():
        GA, PA, r, a, hA = load_g(fa)
        GB, PB, _, _, hB = load_g(fb)
        X = np.vstack([GA, GB])
        n = len(X)
        nB = len(GB)
        label = np.zeros((1, n), bool)
        label[0, len(GA):] = True
        nonempty = X.var(0) > 0                          # drops the hard core (identically 0)
        dr = a / 50
        shell_of = lambda lo, hi: np.nonzero(nonempty & (r + dr / 2 > lo * a + 0.01 * dr) & (r - dr / 2 < hi * a - 0.01 * dr))[0]
        ranges = {'fit r<3a': np.nonzero(nonempty & (r < 3 * a))[0],
                  'beyond 3a<r<=5a': np.nonzero(nonempty & (r > 3 * a))[0]}
        for lo, hi in SHELLS:
            ranges[f'shell {lo}a-{hi}a'] = shell_of(lo, hi)
        out = [f'# ks_gr.py set={tag}: descriptive. g(r) of each pattern from array_stats (.stats)',
               f'# stealthy chi=0.3: {len(GA)} patterns; matched fluid: {len(GB)} patterns; a = {a:.6f}; {X.shape[1]} bins of a/50 up to {r[-1] / a:.2f} a; '
               f'bins non-empty: {int(nonempty.sum())}; fit range r<3a: {len(ranges["fit r<3a"])} bins, beyond: {len(ranges["beyond 3a<r<=5a"])} bins']
        files = [s for s, _ in fa + fb]
        out += pv.provenance([__file__, pv.__file__, ad.__file__],
                             [f'inputs: sha256 of the list of the {len(files)} .stats files {pv.sha_of_files(files)}',
                              f'array_stats of the inputs: {sorted({h["git"] for h in hA + hB})} (program {hA[0].get("program", "?")})'])
        out.append('# reading: the fluid potential was FITTED to the mean g(r) of the eight stealthy patterns of fc for r<3a: the test on r<3a checks the quality '
                   'of the fit and its transfer; it is not an independent hypothesis. r>3a is not constrained by the fit.')
        # ------------------------------------------------------------------ statistics and nulls
        t_obs = pv.t_matrix(X, label)
        stats_obs = {k: (float(pv.chi_and_max(t_obs, c)[0][0]), float(pv.chi_and_max(t_obs, c)[1][0])) for k, c in ranges.items()}
        rng = np.random.default_rng(SEED)
        Lr = pv.label_perms(n, nB, NPERM, rng)
        Tr = pv.t_matrix(X, Lr)
        null_r = {k: pv.chi_and_max(Tr, c) for k, c in ranges.items()}
        if tag == 'fc':
            La = pv.label_all(n, nB)
            Ta = pv.t_matrix(X, La)
            null_e = {k: pv.chi_and_max(Ta, c) for k, c in ranges.items()}
            nlab = len(La)
        out.append(f'# permutation: {NPERM} random labellings between patterns (seed {SEED})'
                   + (f'; exact enumeration of the {nlab} labellings (no Monte Carlo error)' if tag == 'fc' else ''))
        out.append('## per range: statistic, observed value, p value of the permutation, null scale. T_chi = sum t^2 (bins), T_max = max |t|.')
        out.append('## columns: range | bins | T_chi_obs | p_chi | null T_chi: mean sd median 95th 99th, effective independent bins 2m^2/v | T_max_obs | p_max | null T_max median 95th')
        summ = {}
        for k, c in ranges.items():
            chi_o, max_o = stats_obs[k]
            nc, nm = null_r[k]
            pc_r, pm_r = pv.p_random(chi_o, nc), pv.p_random(max_o, nm)
            if tag == 'fc':
                pc, pm = pv.p_exact(chi_o, null_e[k][0]), pv.p_exact(max_o, null_e[k][1])
                nc_, nm_ = null_e[k]
                chk = f' [random {NPERM} check: p_chi {pv.fmt_p(pc_r, NPERM)}, p_max {pv.fmt_p(pm_r, NPERM)}]'
                spc, spm = f'{pc:.3g} (exact)', f'{pm:.3g} (exact)'
            else:
                pc, pm, nc_, nm_ = pc_r, pm_r, nc, nm
                spc, spm = pv.fmt_p(pc, NPERM), pv.fmt_p(pm, NPERM)
                chk = ''
            m, v = nc_.mean(), nc_.var()
            out.append(f'{k} | {len(c)} | {chi_o:.1f} | {spc} | {m:.1f} {np.sqrt(v):.1f} {np.median(nc_):.1f} {np.quantile(nc_, 0.95):.1f} {np.quantile(nc_, 0.99):.1f} nu_eff={2 * m * m / v:.1f} | '
                       f'{max_o:.2f} | {spm} | {np.median(nm_):.2f} {np.quantile(nm_, 0.95):.2f}{chk}')
            summ[k] = (chi_o, pc, max_o, pm)
        # Holm over the five shells (descriptive follow-up with the same labellings)
        def holm(ps):
            o = np.argsort(ps)
            res = np.empty(len(ps))
            run = 0.0
            for rank, i in enumerate(o):
                run = max(run, (len(ps) - rank) * ps[i])
                res[i] = min(1.0, run)
            return res
        sh = [k for k in ranges if k.startswith('shell')]
        out.append('## Holm over the five shells (descriptive follow-up, same permutations): p_chi adjusted ' +
                   ' '.join(f'{k.split()[1]}:{v:.4f}' for k, v in zip(sh, holm(np.array([summ[k][1] for k in sh])))) + ' ; p_max adjusted ' +
                   ' '.join(f'{k.split()[1]}:{v:.4f}' for k, v in zip(sh, holm(np.array([summ[k][3] for k in sh])))))
        # ------------------------------------------------------------------ halves of one class
        hl = {}
        rngh = np.random.default_rng(SEED + 1)
        for name, G in (('stealthy', GA), ('fluid', GB)):
            m = len(G) // 2
            res = {k: np.empty(NHALF) for k in ('fit r<3a', 'beyond 3a<r<=5a')}
            for i in range(NHALF):
                perm = rngh.permutation(len(G))[:2 * m]
                lab = np.zeros((1, 2 * m), bool)
                lab[0, m:] = True
                t = pv.t_matrix(G[perm], lab)
                for k in res:
                    res[k][i] = pv.chi_and_max(t, ranges[k])[0][0]
            hl[name] = res
            for k in res:
                nul = (null_e if tag == 'fc' else null_r)[k][0]
                out.append(f'halves of {name} ({m} vs {m} patterns), T_chi {k}: median {np.median(res[k]):.1f}, 95th {np.quantile(res[k], 0.95):.1f}; '
                           f'ratio median(halves)/median(null) = {np.median(res[k]) / np.median(nul):.2f}; share of splits with T_chi >= observed {np.mean(res[k] >= stats_obs[k][0]):.4f}')
        # ------------------------------------------------------------------ control: windows of the supplement
        rngb = np.random.default_rng(SEED + 2)
        out.append('## control of SI S4: relative difference (fluid/stealthy - 1) of the mean g(r) in a window, bootstrap over patterns (95 % interval)')
        for lo, hi in ((0.8, 1.2), (1.3, 1.7), (0.0, 3.0), (3.0, 3.1), (3.3, 3.6), (3.9, 4.3), (4.6, 5.0)):
            est, ci, nb = window_ratio(GA, GB, r, lo * a, hi * a, rngb)
            out.append(f'window {lo}a-{hi}a ({nb} bins): {100 * est:+.2f} % [{100 * ci[0]:+.2f}, {100 * ci[1]:+.2f}]')
        # jump of the class-mean g across r_c = 3a (the fluid potential has a step there; if g(r) were
        # continuous in the cavity function y(r) = g exp(u/kT), a step du gives a ratio exp(-du/kT); the measured ratio is printed, du is not inferred here)
        ib = int(np.nonzero(r < 3 * a)[0][-1])
        out.append(f'## jump of the class-mean g across r_c = 3a: bins centred at {r[ib] / a:.4f}a and {r[ib + 1] / a:.4f}a')
        for cn, G in (('stealthy', GA), ('fluid', GB)):
            out.append(f'{cn}: g = {G[:, ib].mean():.4f} -> {G[:, ib + 1].mean():.4f}, ratio {G[:, ib + 1].mean() / G[:, ib].mean():.3f}')
        # windowed profile for the figure: relative difference of the class means in windows of 5 bins (0.1 a), bootstrap over patterns
        w5 = 5
        nwin = len(r) // w5
        GAw = GA[:, :nwin * w5].reshape(len(GA), nwin, w5).mean(2)
        GBw = GB[:, :nwin * w5].reshape(len(GB), nwin, w5).mean(2)
        rw = r[:nwin * w5].reshape(nwin, w5).mean(1)
        relw = GBw.mean(0) / np.where(GAw.mean(0) > 0, GAw.mean(0), np.nan) - 1
        bsw = np.array([GBw[rngb.integers(0, len(GB), len(GB))].mean(0) / GAw[rngb.integers(0, len(GA), len(GA))].mean(0).clip(1e-12) - 1 for _ in range(2000)])
        np.savetxt(Path(args.outdir) / f'ks_gr_window_{tag}.tsv', np.c_[rw / a, 100 * relw, 100 * np.nanquantile(bsw, 0.025, axis=0), 100 * np.nanquantile(bsw, 0.975, axis=0)],
                   header=f'ks_gr.py set={tag}: relative difference (%) of the mean g(r), fluid over stealthy, in windows of 5 bins (0.1 a), bootstrap over patterns (2000, 95 % interval)\ncolumns: r/a rel_percent lo hi',
                   fmt='%.6g', delimiter='\t')
        # profile
        mA, mB = GA.mean(0), GB.mean(0)
        seA, seB = GA.std(0, ddof=1) / np.sqrt(len(GA)), GB.std(0, ddof=1) / np.sqrt(len(GB))
        np.savetxt(Path(args.outdir) / f'ks_gr_profile_{tag}.tsv', np.c_[r / a, r, mA, seA, mB, seB, t_obs[0]],
                   header=f'ks_gr.py set={tag}: mean g(r) per class, standard error over patterns, and per-bin t (fluid - stealthy, Welch)\n'
                          f'a = {a:.6f}; {len(GA)} stealthy, {len(GB)} fluid patterns\ncolumns: r/a r g_stealthy se_stealthy g_fluid se_fluid t',
                   fmt='%.7g', delimiter='\t')
        np.savez(Path(args.outdir) / f'ks_gr_{tag}_null.npz',
                 **{f'chi_{i}': (null_e if tag == 'fc' else null_r)[k][0] for i, k in enumerate(ranges)},
                 **{f'max_{i}': (null_e if tag == 'fc' else null_r)[k][1] for i, k in enumerate(ranges)},
                 names=np.array(list(ranges)), chi_obs=np.array([stats_obs[k][0] for k in ranges]),
                 max_obs=np.array([stats_obs[k][1] for k in ranges]),
                 halves_stealthy_fit=hl['stealthy']['fit r<3a'], halves_fluid_fit=hl['fluid']['fit r<3a'])
        text = '\n'.join(out) + '\n'
        (Path(args.outdir) / f'ks_gr_{tag}.txt').write_text(text)
        print(text)


if __name__ == '__main__':
    main()
