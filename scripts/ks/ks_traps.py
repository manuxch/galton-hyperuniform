#!/usr/bin/env python3
"""Descriptive: are the trap-depth distributions of the stealthy pattern and its matched
fluid the same?

    ks_traps.py --depths data/ks/trap_depths_rho0.2.tsv.gz --tag lx_rho0.2 [--strata-by-width]

Input: the per-trap table of trap_depths.py. Unit of resampling: the arrangement. Statistic: the two-sample
KS distance D of the pooled depths of the traps of each class. p value: permutation of the class label between
arrangements (>= 10^4, fixed seed), shuffled inside each box width (the series is balanced: equal numbers per
class at each width), and, as a sensitivity check, over all arrangements without strata. The asymptotic KS p
(treating traps as independent) is printed only to show that it would be wrong. Reference scale: D between random
halves of the arrangements of one class (same strata). Also: the class means with an arrangement-level
bootstrap interval.
Controls (must reproduce the published numbers): trap counts, mean depths (0.139, 0.141) and the trap counts per
depth bin of data/t2/by_barrier.txt.
"""
import argparse
import gzip
import sys
from pathlib import Path

import numpy as np
from scipy.stats import ks_2samp

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hgpaths import DATA  # noqa: E402
import permks  # noqa: E402

NPERM = 20000
NHALF = 10000
BINS = [0, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 1e9]


def load(path):
    arr, cls, lx, dep = [], [], [], []
    with gzip.open(path, 'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            t = line.split()
            arr.append(t[0]); cls.append(t[1]); lx.append(float(t[2])); dep.append(float(t[3]))
    return np.array(arr), np.array(cls), np.array(lx), np.array(dep)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--depths', required=True)
    ap.add_argument('--tag', required=True)
    ap.add_argument('--classes', default='stealthy,fluid')
    ap.add_argument('--outdir', default=str(DATA / 'ks'))
    ap.add_argument('--no-strata', action='store_true', help='single block (no stratification by width)')
    ap.add_argument('--by-barrier-control', default=str(DATA / 't2' / 'by_barrier.txt'))
    args = ap.parse_args()
    A, B = args.classes.split(',')
    arr_s, cls, lx, dep = load(args.depths)
    ua, idx = np.unique(arr_s, return_inverse=True)
    n_arr = len(ua)
    label = np.zeros(n_arr, bool)      # True: class B (fluid)
    width = np.zeros(n_arr)
    for i in range(n_arr):
        m = idx == i
        label[i] = cls[m][0] == B
        width[i] = lx[m][0]
    strata = np.zeros(n_arr, int) if args.no_strata else np.unique(width, return_inverse=True)[1]
    prov = [l.rstrip() for l in gzip.open(args.depths, 'rt') if l.startswith('# provenance')]
    out = [f'# ks_traps.py tag={args.tag}: descriptive. Input {args.depths}',
           f'# {A} vs {B}; arrangements {int((~label).sum())} {A}, {int(label.sum())} {B}; '
           f'traps {int((~label[idx]).sum())} {A}, {int(label[idx].sum())} {B}',
           f'# permutations {NPERM} (seed 20261204), half-splits {NHALF}; strata: '
           f'{"none" if args.no_strata else "box width Lx"} ({len(np.unique(strata))} blocks)']
    out += permks.provenance([args.depths, __file__, permks.__file__]) + ['# provenance of the input table:'] + prov
    out.append(f'# Monte Carlo standard error of a permutation p: sqrt(p(1-p)/{NPERM}) (0.0019 at p=0.08, 0.0011 at p=0.023)')
    # ---- controls
    out.append('## mean depth per class, mean over traps, SE and 95 % interval by arrangement bootstrap'
               + (' (control: published 0.139 and 0.141)' if args.tag.startswith('lx') else ''))
    rng = np.random.default_rng(7)
    S = np.bincount(idx, weights=dep, minlength=n_arr)
    N = np.bincount(idx, minlength=n_arr).astype(float)
    means = {}
    for c, lab in ((A, False), (B, True)):
        k = np.nonzero(label == lab)[0]
        bs = []
        for _ in range(4000):
            r = rng.choice(k, len(k))
            bs.append(S[r].sum() / N[r].sum())
        means[c] = S[k].sum() / N[k].sum()
        out.append(f'{c} arrangements {len(k)} traps {int(N[k].sum())} mean {means[c]:.5f} se_arr {np.std(bs):.5f} '
                   f'ci95 [{np.quantile(bs, 0.025):.5f}, {np.quantile(bs, 0.975):.5f}]')
    k0, k1 = np.nonzero(~label)[0], np.nonzero(label)[0]
    bs = []
    for _ in range(4000):
        r0, r1 = rng.choice(k0, len(k0)), rng.choice(k1, len(k1))
        bs.append(S[r1].sum() / N[r1].sum() - S[r0].sum() / N[r0].sum())
    out.append(f'difference of means ({B} - {A}) {means[B] - means[A]:+.5f} ci95 [{np.quantile(bs, 0.025):+.5f}, {np.quantile(bs, 0.975):+.5f}] (arrangement bootstrap)')
    if Path(args.by_barrier_control).exists() and args.tag.startswith('lx'):
        pub = [l.split() for l in open(args.by_barrier_control) if not l.startswith('#')]
        ok = True
        for j, row in enumerate(pub):
            for c, col, lab in ((A, 2, False), (B, 3, True)):
                n = int(((np.digitize(dep, BINS) - 1 == j) & (label[idx] == lab)).sum())
                ok &= n == int(row[col])
        out.append(f'control: trap counts per depth bin equal those of t2/{Path(args.by_barrier_control).name}: {ok}')
    # ---- test
    rng = np.random.default_rng(20261204)
    d_obs, d_perm, p = permks.ks_perm(dep, idx, label, strata, NPERM, rng)
    out.append('## KS two-sample on pooled trap depths, permutation of the class label between arrangements')
    out.append(f'D = {d_obs:.5f}; p_perm = {p:.4f} +- {permks.mc_se(p, NPERM):.4f} (Monte Carlo; {NPERM} permutations); null D of the permutation: median {np.median(d_perm):.5f}, '
               f'95th pct {np.quantile(d_perm, 0.95):.5f}, 99th pct {np.quantile(d_perm, 0.99):.5f}, max {d_perm.max():.5f}')
    if not args.no_strata:
        rng = np.random.default_rng(20261205)
        _, d_perm2, p2 = permks.ks_perm(dep, idx, label, None, NPERM, rng)
        out.append(f'sensitivity, no strata: p_perm = {p2:.4f} +- {permks.mc_se(p2, NPERM):.4f}; null D median {np.median(d_perm2):.5f}, 95th pct {np.quantile(d_perm2, 0.95):.5f}')
    # difference of mean depths, same permutation scheme (a second, more sensitive statistic)
    def dmean(lab):
        return S[lab].sum() / N[lab].sum() - S[~lab].sum() / N[~lab].sum()
    rng = np.random.default_rng(20261206)
    dm_obs = dmean(label)
    dm_perm = np.array([dmean(permks.shuffle_within(label, strata, rng)) for _ in range(NPERM)])
    pm = (1 + np.sum(np.abs(dm_perm) >= abs(dm_obs))) / (1 + NPERM)
    out.append(f'difference of mean depths ({B} - {A}) = {dm_obs:+.5f}; two-sided p_perm = {pm:.4f} +- {permks.mc_se(pm, NPERM):.4f}; null sd {dm_perm.std():.5f}')
    ks = ks_2samp(dep[~label[idx]], dep[label[idx]])
    out.append(f'for comparison only (treats traps as independent; not valid): asymptotic KS p = {ks.pvalue:.3g}')
    # ---- per width
    if not args.no_strata:
        out.append('## per box width (permutation inside the width, 20000 perms): Lx, arrangements per class, traps per class, D, p, null95, class means and their difference (note the sign of the difference by width)')
        for w in np.unique(width):
            ma = width == w
            sel = np.nonzero(ma)[0]
            remap = -np.ones(n_arr, int); remap[sel] = np.arange(len(sel))
            keep = ma[idx]
            d, dp, pw = permks.ks_perm(dep[keep], remap[idx[keep]], label[sel], None, NPERM, np.random.default_rng(int(w * 1000)))
            ms = S[sel][~label[sel]].sum() / N[sel][~label[sel]].sum()
            mf = S[sel][label[sel]].sum() / N[sel][label[sel]].sum()
            out.append(f'{w:.3f} {int((~label[sel]).sum())} {int(label[sel].sum())} '
                       f'{int((~label[idx[keep]]).sum())} {int(label[idx[keep]].sum())} D={d:.5f} p={pw:.4f}+-{permks.mc_se(pw, NPERM):.4f} '
                       f'null95={np.quantile(dp, 0.95):.5f} mean_{A}={ms:.5f} mean_{B}={mf:.5f} diff({B}-{A})={mf - ms:+.5f}')
    # ---- scale: halves of one class
    out.append('## reference scale: D between two random halves of the arrangements of one class (same strata)')
    out.append('## each half has half the arrangements, so D is larger by ~sqrt(2) than at the full size (the ratio of the median of the halves to the median of the permutation null is printed as a check); the columns "scaled" divide D by sqrt(2)')
    halves = {}
    for c, lab in ((A, False), (B, True)):
        h = permks.halves_null(dep, idx, label == lab, strata, NHALF, np.random.default_rng(11 + int(lab)))
        halves[c] = h
        hs = h / np.sqrt(2)
        out.append(f'{c}: raw median {np.median(h):.5f}, 95th pct {np.quantile(h, 0.95):.5f}; ratio median(halves)/median(null) = {np.median(h) / np.median(d_perm):.2f}; '
                   f'scaled (D/sqrt2): median {np.median(hs):.5f}, 95th pct {np.quantile(hs, 0.95):.5f}, 99th pct {np.quantile(hs, 0.99):.5f}; '
                   f'share of splits with D/sqrt2 >= D_obs: {np.mean(hs >= d_obs):.4f} (raw, uncorrected: {np.mean(h >= d_obs):.4f})')
    text = '\n'.join(out) + '\n'
    Path(args.outdir, f'ks_traps_{args.tag}.txt').write_text(text)
    np.savez(Path(args.outdir, f'ks_traps_{args.tag}_null.npz'), d_obs=d_obs, d_perm=d_perm, **{f'halves_{c}': h for c, h in halves.items()})
    sys.stdout.write(text)


if __name__ == '__main__':
    main()
