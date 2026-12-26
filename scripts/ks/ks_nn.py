#!/usr/bin/env python3
"""Descriptive: is the distribution of first-neighbour distances of the matched fluid that of the
stealthy pattern?

    ks_nn.py [--arrays runs/arrays] [--outdir data/ks]

The first-neighbour distance of every obstacle is computed from the obstacle files (periodic in x, open in y, as the
dynamics sees it; it reproduces the nn_mean and nn_sd of array_stats to 1e-9). Sets: fc (8 + 12 patterns, the
fluid_control set of Table S4), t1_0.2 and t1_0.1 (30 + 30, the production arrangements of SI S3). Unit of resampling:
the pattern (the neighbours of one pattern are not independent). Statistic: D of the two-sample KS of the pooled
distances d/a of each class (every obstacle counts once); p: permutation of the class label between patterns (20000,
seed 20261206); no asymptotic p. Reference scale: D between two random halves of one class, multiplied by
sqrt(n_eff_half / n_eff_full) with n_eff = 1/(1/nA + 1/nB), which is 1/sqrt(2) for 30 + 30 (halves of 15 + 15) and different
for 8 + 12 (halves of 4 + 4 and 6 + 6); the ratio of the median of the halves to the median of the null is printed as a check.
Controls (they must reproduce the published numbers): mean and standard deviation of d/a per pattern, class mean with its
standard error over patterns (Table S4: 0.7440 +- 0.0008 and 0.7444 +- 0.0010; 0.1386 and 0.1453; SI S4: mean within
0.6 %, spread 3.6 % larger over 30 patterns). Also the class difference of the per-pattern mean and sd by a Welch-t
permutation test (a more sensitive but narrower statistic).
"""
import argparse
import sys
from pathlib import Path

import numpy as np
from scipy.stats import ks_2samp

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hgpaths import DATA, RUNS  # noqa: E402
import arrdata as ad  # noqa: E402
import permks  # noqa: E402
import permvec as pv  # noqa: E402

NPERM = 20000
NHALF = 10000
SEED = 20261206


def neff(nA, nB):
    return 1.0 / (1.0 / nA + 1.0 / nB)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--arrays', default=str(RUNS / 'arrays'))
    ap.add_argument('--outdir', default=str(DATA / 'ks'))
    args = ap.parse_args()
    allsets = ad.sets(args.arrays)
    # ------------------------------------------------------------ distances
    dist = {}
    for tag, (fa, fb) in allsets.items():
        for cls, files in (('stealthy', fa), ('fluid', fb)):
            ds, aa = [], None
            for sp, op in files:
                h, pts = ad.read_obs(op)
                a = float(rho_a(h))
                ds.append(ad.nn_distances(pts, float(h['Lx'])) / a)
                aa = a
            dist[(tag, cls)] = ds
    for tag, (fa, fb) in allsets.items():
        dA, dB = dist[(tag, 'stealthy')], dist[(tag, 'fluid')]
        ds = dA + dB
        n_arr = len(ds)
        arr = np.concatenate([np.full(len(d), i) for i, d in enumerate(ds)])
        values = np.concatenate(ds)
        label = np.zeros(n_arr, bool)
        label[len(dA):] = True
        files = [p for pair in (fa + fb) for p in pair]
        out = [f'# ks_nn.py set={tag}: descriptive. Distances d/a to the first neighbour of every obstacle',
               f'# stealthy chi=0.3: {len(dA)} patterns, {sum(len(d) for d in dA)} obstacles; matched fluid: {len(dB)} patterns, {sum(len(d) for d in dB)} obstacles; '
               f'permutations {NPERM} (seed {SEED}), half-splits {NHALF}; fc (8 + 12 patterns): exact enumeration of the 125970 labellings']
        out += pv.provenance([__file__, pv.__file__, ad.__file__, permks.__file__],
                             [f'inputs: sha256 of the list of the {len(files)} .stats and .obs files {pv.sha_of_files(files)}'])
        out.append(f'# Monte Carlo standard error of a permutation p: sqrt(p(1-p)/{NPERM}) (0.0019 at p=0.08)')
        # ---- controls: per pattern mean and sd
        m = np.array([d.mean() for d in ds])
        s = np.array([d.std() for d in ds])
        out.append('## control: per-pattern mean and standard deviation of d/a (population sd inside the pattern); class mean, standard error over patterns')
        res = {}
        for name, v in (('mean', m), ('sd', s)):
            va, vb = v[:len(dA)], v[len(dA):]
            ea, eb = va.std(ddof=1) / np.sqrt(len(va)), vb.std(ddof=1) / np.sqrt(len(vb))
            rel = vb.mean() / va.mean() - 1
            res[name] = (va.mean(), ea, vb.mean(), eb, rel)
            out.append(f'{name}: stealthy {va.mean():.4f} +- {ea:.4f}, fluid {vb.mean():.4f} +- {eb:.4f}, difference {100 * rel:+.2f} %')
        # ---- KS with permutation
        rng = np.random.default_rng(SEED)
        d_obs, d_perm, p = permks.ks_perm(values, arr, label, None, NPERM, rng)
        out.append('## KS two-sample on the pooled d/a, permutation of the class label between patterns')
        if tag == 'fc':
            # 8 + 12 patterns: every one of the C(20, 12) = 125970 labellings is enumerated (exact p, no Monte Carlo error)
            La = pv.label_all(n_arr, len(dB))
            ksx = permks.KS(values, arr, n_arr)
            d_ex = np.array([ksx.stat(l) for l in La])
            p_ex = float(np.mean(d_ex >= d_obs * (1 - 1e-12)))
            out.append(f'D = {d_obs:.5f}; exact p_perm = {p_ex:.3g} ({int(round(p_ex * len(La)))} of the {len(La)} labellings reach it, the observed one included; no Monte Carlo error); '
                       f'null D (exact): median {np.median(d_ex):.5f}, 95th pct {np.quantile(d_ex, 0.95):.5f}, 99th pct {np.quantile(d_ex, 0.99):.5f}, max {d_ex.max():.5f}; '
                       f'check with {NPERM} random permutations: p = {pv.fmt_p(p, NPERM)}')
            d_perm = d_ex
        else:
            out.append(f'D = {d_obs:.5f}; p_perm = {pv.fmt_p(p, NPERM)} (Monte Carlo; {NPERM} permutations); null D: median {np.median(d_perm):.5f}, '
                       f'95th pct {np.quantile(d_perm, 0.95):.5f}, 99th pct {np.quantile(d_perm, 0.99):.5f}, max {d_perm.max():.5f}')
        k = ks_2samp(np.concatenate(dA), np.concatenate(dB))
        out.append(f'check: D of scipy.stats.ks_2samp {k.statistic:.5f}; asymptotic p {k.pvalue:.3g} (treats obstacles as independent; not valid, shown to compare)')
        # location of D
        xs = np.sort(values)
        FA = np.searchsorted(np.sort(np.concatenate(dA)), xs, side='right') / sum(len(d) for d in dA)
        FB = np.searchsorted(np.sort(np.concatenate(dB)), xs, side='right') / sum(len(d) for d in dB)
        j = np.argmax(np.abs(FA - FB))
        out.append(f'D attained at d/a = {xs[j]:.4f} (F_stealthy - F_fluid = {FA[j] - FB[j]:+.5f})')
        # ---- per-pattern mean and sd, Welch-t permutation
        Xms = np.c_[m, s]
        rng2 = np.random.default_rng(SEED + 1)
        Lr = La if tag == 'fc' else pv.label_perms(n_arr, len(dB), NPERM, rng2)
        Tr = np.abs(pv.t_matrix(Xms, Lr))
        To = np.abs(pv.t_matrix(Xms, label[None, :]))[0]
        for j2, name in enumerate(('mean', 'sd')):
            tt = pv.t_matrix(Xms, label[None, :])[0, j2]
            if tag == 'fc':
                pp = pv.p_exact(To[j2], Tr[:, j2])
                sp = f'{pp:.3g} (exact)'
            else:
                pp = pv.p_random(To[j2], Tr[:, j2])
                sp = pv.fmt_p(pp, NPERM)
            out.append(f'per-pattern {name} of d/a: Welch t (fluid - stealthy) = {tt:+.2f}; permutation two-sided p = {sp}; null |t| 95th pct {np.quantile(Tr[:, j2], 0.95):.2f}')
        # ---- halves of one class
        out.append('## reference scale: D between two random halves of the patterns of one class, times sqrt(n_eff_half / n_eff_full)')
        halves = {}
        for cls, lab, nc in (('stealthy', False, len(dA)), ('fluid', True, len(dB))):
            h = permks.halves_null(values, arr, label == lab, None, NHALF, np.random.default_rng(SEED + 5 + int(lab)))
            f = np.sqrt(neff(nc // 2, nc - nc // 2) / neff(len(dA), len(dB)))
            hs = h * f
            halves[cls] = h
            out.append(f'{cls} halves ({nc // 2} + {nc - nc // 2}): raw median {np.median(h):.5f}, 95th pct {np.quantile(h, 0.95):.5f}; factor {f:.3f}; scaled: median {np.median(hs):.5f}, '
                       f'95th pct {np.quantile(hs, 0.95):.5f}; ratio median(raw)/median(null) = {np.median(h) / np.median(d_perm):.2f} (expected {1 / f:.2f}); '
                       f'share of splits with scaled D >= D_obs: {np.mean(hs >= d_obs):.4f}')
        # ---- the ECDF difference on a grid for the figure
        grid = np.linspace(0, 2.0, 801)
        FA = np.searchsorted(np.sort(np.concatenate(dA)), grid, side='right') / sum(len(d) for d in dA)
        FB = np.searchsorted(np.sort(np.concatenate(dB)), grid, side='right') / sum(len(d) for d in dB)
        np.savetxt(Path(args.outdir) / f'ks_nn_ecdf_{tag}.tsv', np.c_[grid, FA, FB], fmt='%.7g', delimiter='\t',
                   header=f'ks_nn.py set={tag}: ECDF of d/a (first neighbour) of the pooled obstacles, stealthy chi=0.3 and fluid\ncolumns: d/a F_stealthy F_fluid')
        np.savez(Path(args.outdir) / f'ks_nn_{tag}_null.npz', d_obs=d_obs, d_perm=d_perm,
                 halves_stealthy=halves['stealthy'], halves_fluid=halves['fluid'],
                 pattern_mean=m, pattern_sd=s, n_stealthy=len(dA))
        text = '\n'.join(out) + '\n'
        (Path(args.outdir) / f'ks_nn_{tag}.txt').write_text(text)
        print(text)


def rho_a(h):
    return (float(h['rho_O'])) ** -0.5


if __name__ == '__main__':
    main()
