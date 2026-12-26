#!/usr/bin/env python3
"""Descriptive: do the stealthy pattern and its matched fluid have the same exit distribution of
the lateral displacement dx at every grain size of S1?

    ks_exit.py --runs runs/s1/runs --arrays runs/arrays/s1 [--outdir data/ks]

Data: the trajectories of the S1 sweep, read only through `hg_trajectories.read_trajectories` (via the loader
`sieve.load`, which this script imports; the tests of sieve.py are NOT run). dx is in physical units (rescaled
value times d'), only for the grains that leave. The unit is the arrangement: 20 stealthy and 20 matched-fluid
arrangements (arr000-019 of T1), one run of 500 grains each at every d'. Both halves of the study's parity split
are used (the published S1c ratios 0.97-0.99 are those of the confirmation half alone: 12 stealthy and 5 fluid
arrangements; with C(17,5) = 6188 assignments the permutation p is enumerated exactly, see below).

Statistics, both on the pooled grains of each class (a grain counts once, as in the study):
  D    two-sample KS distance;
  chi2 homogeneity of the 1-unit histograms of the study (-90..90, plus two overflow bins), adjacent bins merged so
       that every bin of the pooled histogram has >= 20 grains (the merging is fixed before any permutation).
p values: permutation of the class label between arrangements (20000, seed 20261204); the same permutation is applied
at every size (the arrangements are the same), which gives the min-p (Westfall-Young) adjusted p for "any size
differs"; the Holm adjustment over the five sizes is also given. Reference scale: the statistics between two random
halves (10 + 10 arrangements) of one class; since each half has half the arrangements, D is divided by sqrt(2) before
it is compared with the full-size observed D.
Controls: the aggregated histograms must equal data/exit_hist.dat of S1, and the ratios of standard deviations
(geometric mean over arrangements of the sd, Welch interval on the log, as S1c) must equal those of sieve_confirm.txt
and sieve_dev.txt, computed here by an independent implementation of the S1c formula.
"""
import argparse
import math
import sys
from pathlib import Path

import itertools

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hgpaths import DATA  # noqa: E402
sys.path.insert(0, str(HERE.parent / 's1'))
import permks  # noqa: E402
import sieve  # noqa: E402  (only its loader is used)

NPERM = 20000
NHALF = 10000
EDGES = np.arange(-90.0, 90.0001, 1.0)
SIZES = [0.4, 0.6, 0.8, 1.0, 1.2]
MIN_POOLED = 20


def counts_with_overflow(x):
    h = np.histogram(x, EDGES)[0]
    return np.concatenate([[np.sum(x < -90.0)], h, [np.sum(x > 90.0)]]).astype(int)


def merge_bins(pooled, minc):
    """Group index of each bin: adjacent bins merged until each group has >= minc pooled counts (left to right,
    the remainder joins the last group)."""
    g, acc, cur = np.zeros(len(pooled), int), 0, 0
    for i, c in enumerate(pooled):
        g[i] = cur
        acc += c
        if acc >= minc:
            cur, acc = cur + 1, 0
    if acc and cur > 0:
        g[g == cur] = cur - 1
    return g


def read_hist(path):
    out = {}
    for line in open(path):
        if line.startswith('#'):
            continue
        f = line.split()
        out[(f[0], float(f[1]))] = (int(f[2]), np.array([int(c) for c in f[4:]]))
    return out


def s1c_ratio(runs, size, half=None):
    """S1c formula: geometric mean over arrangements of the sd of dx, ratio stealthy/fluid, Welch interval on the log
    (2.0 standard errors, as sieve.py)."""
    sds = {}
    for kind in ('stealthy', 'fluid'):
        g = {}
        for r in runs:
            if r['kind'] == kind and r['size'] == size and (half is None or r['half'] == half):
                g.setdefault(r['arr'], []).append(r['dx'])
        sds[kind] = np.array([math.log(np.concatenate(v).std(ddof=1)) for v in g.values()])
    a, b = sds['stealthy'], sds['fluid']
    d = a.mean() - b.mean()
    se = math.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b))
    return math.exp(d), math.exp(d - 2 * se), math.exp(d + 2 * se), len(a), len(b)


def parse_published(path):
    out, on = {}, False
    for line in open(path):
        if line.startswith('S1c'):
            on = True
            continue
        if on and line.startswith('    d\'='):
            f = line.replace('[', ' ').replace(']', ' ').replace(',', ' ').split()
            out[float(f[0][3:])] = tuple(float(v) for v in f[1:4])
        elif on and line.startswith('cells'):
            break
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--runs', required=True)
    ap.add_argument('--arrays', required=True)
    ap.add_argument('--outdir', default=str(DATA / 'ks'))
    ap.add_argument('--hist-control', default=str(DATA / 's1' / 'exit_hist.dat'))
    ap.add_argument('--published-dir', default=str(DATA / 's1'))
    args = ap.parse_args()
    runs = [r for r in sieve.load(argparse.Namespace(runs=[args.runs], arrays=args.arrays))
            if r['kind'] in ('stealthy', 'fluid')]
    arrs = sorted({(r['kind'], r['arr']) for r in runs})
    aidx = {a: i for i, a in enumerate(arrs)}
    n_arr = len(arrs)
    label = np.array([k == 'fluid' for k, _ in arrs])
    out = ['# ks_exit.py: descriptive. S1 trajectories ' + args.runs,
           f'# arrangements: {int((~label).sum())} stealthy, {int(label.sum())} fluid; one run (500 grains) per arrangement and size; '
           f'{len(runs)} runs; permutations {NPERM} (seed 20261204), half-splits {NHALF}']
    out += permks.provenance([args.hist_control, __file__, permks.__file__])
    out.append('# Monte Carlo standard error of a permutation p: sqrt(p(1-p)/20000) (0.0019 at p=0.07, 0.0031 at p=0.25, 0.0035 at p=0.5); the exact p of the confirmation half have none')
    # ---- arrays of dx per (size, arrangement index)
    per = {s: [np.zeros(0)] * n_arr for s in SIZES}
    nrun = {s: np.zeros(n_arr, int) for s in SIZES}
    for r in runs:
        i = aidx[(r['kind'], r['arr'])]
        if r['size'] in per:
            per[r['size']][i] = r['dx']
            nrun[r['size']][i] += 1
    assert all((nrun[s] == 1).all() for s in SIZES), 'expected exactly one run per arrangement and size'
    half = np.array([next(r['half'] for r in runs if (r['kind'], r['arr']) == a) for a in arrs])
    # ---- control 1: aggregated histograms
    out.append('## control 1: aggregated histograms against ' + args.hist_control + ' (counts per 1-unit bin, n exited, n in range)')
    hist = read_hist(args.hist_control)
    ok_all = True
    for s in SIZES:
        for kind, lab in (('stealthy', False), ('fluid', True)):
            x = np.concatenate([per[s][i] for i in np.nonzero(label == lab)[0]])
            h = np.histogram(x, EDGES)[0]
            n, href = hist[(kind, s)]
            same = (n == len(x)) and np.array_equal(h, href) and int(h.sum()) == int(href.sum())
            ok_all &= same
            out.append(f'{kind} d\'={s:g}: n_exited {len(x)} (published {n}), histogram identical: {same}')
    out.append(f'control 1 passed: {ok_all}')
    # ---- control 2: sd ratio
    out.append('## control 2: ratio of sd of dx stealthy/fluid, geometric mean over arrangements, interval 2 SE of the log (S1c formula, own implementation)')
    pub = {h: parse_published(Path(args.published_dir) / f'sieve_{n}.txt') for h, n in ((1, 'confirm'), (0, 'dev'))}
    ok2 = True
    for h, name in ((1, 'confirm half'), (0, 'dev half'), (None, 'both halves')):
        for s in SIZES:
            r, lo, hi, na, nb = s1c_ratio(runs, s, h)
            txt = f'{name} d\'={s:g}: {r:.3f} [{lo:.3f}, {hi:.3f}] ({na} stealthy, {nb} fluid arrangements)'
            if h is not None:
                p = pub[h][s]
                same = all(abs(a - b) < 6e-4 for a, b in zip((r, lo, hi), p))
                ok2 &= same
                txt += f'; published {p[0]:.3f} [{p[1]:.3f}, {p[2]:.3f}] reproduced: {same}'
            out.append(txt)
    out.append(f'control 2 passed: {ok2}')
    if not (ok_all and ok2):
        out.append('STOP: a control did not reproduce the published numbers; no test was run.')
        Path(args.outdir, 'ks_exit.txt').write_text('\n'.join(out) + '\n')
        sys.stdout.write('\n'.join(out) + '\n')
        return 1
    # ---- statistics
    ksobj, cnt, grp = {}, {}, {}
    for s in SIZES:
        vals = np.concatenate(per[s])
        arr = np.concatenate([np.full(len(per[s][i]), i) for i in range(n_arr)])
        ksobj[s] = permks.KS(vals, arr, n_arr)
        cnt[s] = np.array([counts_with_overflow(per[s][i]) for i in range(n_arr)])
        grp[s] = merge_bins(cnt[s].sum(axis=0), MIN_POOLED)
    def merged(s):
        k = grp[s].max() + 1
        return np.stack([np.bincount(grp[s], weights=cnt[s][i], minlength=k) for i in range(n_arr)])
    cm = {s: merged(s) for s in SIZES}
    obs_D = np.array([ksobj[s].stat(label) for s in SIZES])
    obs_X = np.array([permks.chi2_stat(cm[s], label) for s in SIZES])
    rng = np.random.default_rng(20261204)
    strata = np.zeros(n_arr, int)
    PD = np.empty((NPERM, len(SIZES)))
    PX = np.empty((NPERM, len(SIZES)))
    for b in range(NPERM):
        lab = permks.shuffle_within(label, strata, rng)
        for j, s in enumerate(SIZES):
            PD[b, j] = ksobj[s].stat(lab)
            PX[b, j] = permks.chi2_stat(cm[s], lab)
    def pvals(obs, perm):
        return (1 + (perm >= obs).sum(axis=0)) / (1 + len(perm))
    def minp(obs, perm):
        """p per size and the min-p (Westfall-Young) p of "some size differs". The p of a permutation draw b is
        #{draws >= draw b, itself included} / (1 + n), the same convention as the observed value."""
        pobs = pvals(obs, perm)
        pp = np.empty_like(perm)
        for j in range(perm.shape[1]):
            srt = np.sort(perm[:, j])
            pp[:, j] = (len(perm) - np.searchsorted(srt, perm[:, j], side='left')) / (1 + len(perm))
        return pobs, (1 + np.sum(pp.min(axis=1) <= pobs.min())) / (1 + len(perm))
    pD, minpD = minp(obs_D, PD)
    pX, minpX = minp(obs_X, PX)
    def holm(p):
        o = np.argsort(p)
        adj = np.empty_like(p)
        run = 0
        for rank, i in enumerate(o):
            run = max(run, min(1.0, (len(p) - rank) * p[i]))
            adj[i] = run
        return adj
    nbins = {s: int(grp[s].max() + 1) for s in SIZES}
    out.append('## KS on pooled grains, permutation of the class label between arrangements (20 stealthy vs 20 fluid)')
    out.append("columns: d' grains_stealthy grains_fluid D p_perm p_holm | null D median, 95th, 99th pct")
    for j, s in enumerate(SIZES):
        ns = int(sum(len(per[s][i]) for i in np.nonzero(~label)[0]))
        nf = int(sum(len(per[s][i]) for i in np.nonzero(label)[0]))
        out.append(f"{s:g} {ns} {nf} D={obs_D[j]:.5f} p={pD[j]:.4f}+-{permks.mc_se(pD[j], NPERM):.4f} p_holm={holm(pD)[j]:.4f} | null {np.median(PD[:, j]):.5f} "
                   f"{np.quantile(PD[:, j], 0.95):.5f} {np.quantile(PD[:, j], 0.99):.5f}")
    out.append(f'any size differs (min-p over the five sizes, same permutations): p = {minpD:.4f}')
    out.append('## chi-square of homogeneity of the 1-unit histograms (bins merged to >= 20 pooled grains; two overflow bins), same permutations')
    out.append("columns: d' bins chi2 p_perm p_holm | null chi2 median, 95th pct (asymptotic: bins - 1 dof)")
    for j, s in enumerate(SIZES):
        out.append(f"{s:g} {nbins[s]} chi2={obs_X[j]:.2f} p={pX[j]:.4f}+-{permks.mc_se(pX[j], NPERM):.4f} p_holm={holm(pX)[j]:.4f} | null {np.median(PX[:, j]):.2f} "
                   f"{np.quantile(PX[:, j], 0.95):.2f} (dof {nbins[s] - 1})")
    out.append(f'any size differs (min-p over the five sizes): p = {minpX:.4f}')
    # ---- confirmation half alone: exact permutation p (all C(17, 5) assignments of the fluid label)
    sel = np.nonzero(half == 1)[0]
    nf_c = int(label[sel].sum())
    n_assign = math.comb(len(sel), nf_c)
    out.append(f'## confirmation half alone (the half of the published 0.97-0.99): {len(sel) - nf_c} stealthy and {nf_c} fluid arrangements; '
               f'exact permutation p over all C({len(sel)},{nf_c}) = {n_assign} assignments of the class label (no Monte Carlo error). '
               'Observed value included; chi2 bins re-merged (>= 20 grains) on the pooled grains of this half. Holm over the five sizes.')
    out.append("columns: d' D p_exact | chi2 (bins) p_exact | (Holm adjusted p: KS, chi2)")
    remap = -np.ones(n_arr, int)
    remap[sel] = np.arange(len(sel))
    lab_c = label[sel]
    assigns = [np.isin(np.arange(len(sel)), c) for c in itertools.combinations(range(len(sel)), nf_c)]
    rows = []
    for s_ in SIZES:
        vals = np.concatenate([per[s_][i] for i in sel])
        arr = np.concatenate([np.full(len(per[s_][i]), remap[i]) for i in sel])
        kc = permks.KS(vals, arr, len(sel))
        cc = np.array([counts_with_overflow(per[s_][i]) for i in sel])
        gc = merge_bins(cc.sum(axis=0), MIN_POOLED)
        cmm = np.stack([np.bincount(gc, weights=cc[i], minlength=gc.max() + 1) for i in range(len(sel))])
        dobs, xobs = kc.stat(lab_c), permks.chi2_stat(cmm, lab_c)
        dd = np.array([kc.stat(a_) for a_ in assigns])
        xx = np.array([permks.chi2_stat(cmm, a_) for a_ in assigns])
        rows.append((s_, dobs, np.mean(dd >= dobs - 1e-12), xobs, int(gc.max() + 1), np.mean(xx >= xobs - 1e-9)))
    hk = holm(np.array([r[2] for r in rows]))
    hx = holm(np.array([r[5] for r in rows]))
    for j, r in enumerate(rows):
        out.append(f"{r[0]:g} D={r[1]:.5f} p={r[2]:.4f} | chi2={r[3]:.2f} ({r[4]} bins) p={r[5]:.4f} | holm {hk[j]:.4f} {hx[j]:.4f}")
    out.append('note: chosen after the fact (it is the half the draft quotes) and unadjusted p are not to be read alone; Holm is over the five sizes only.')
    # ---- pairing: is the same-index stealthy/fluid pair correlated?
    out.append('## pairing check (R4): Pearson/Spearman correlation across the 20 index pairs (arrNNN of stealthy and fluid) of per-arrangement statistics')
    idx_of = {}
    orig = sieve.original_sha(args.arrays)
    import re
    for d_ in sorted(Path(args.runs).glob('*/trajectories.dat')):
        kind, size = sieve.parse_name(d_.parent.name)
        if kind not in ('stealthy', 'fluid'):
            continue
        hd, _ = sieve.read_trajectories(d_)
        m = re.search(r'_arr(\d+)_', hd['obstacle_file'])
        idx_of[(kind, orig[hd['obstacle_sha256_body']])] = int(m.group(1))
    from scipy.stats import pearsonr, spearmanr
    byk = {}
    for i, (k, a_) in enumerate(arrs):
        byk[(k, idx_of[(k, a_)])] = i
    for s_ in SIZES:
        for name, f in (('log sd dx', lambda x: math.log(x.std(ddof=1))), ('mean dx', lambda x: x.mean()), ('fraction exited', lambda x: len(x) / 500)):
            xs = np.array([f(per[s_][byk[('stealthy', k)]]) for k in range(20)])
            xf = np.array([f(per[s_][byk[('fluid', k)]]) for k in range(20)])
            out.append(f"d'={s_:g} {name}: pearson {pearsonr(xs, xf)[0]:+.2f}, spearman {spearmanr(xs, xf)[0]:+.2f}")
    # ---- halves null
    out.append('## reference scale: statistic between two random halves (10 + 10 arrangements) of one class (10000 splits)')
    out.append('## each half has half the arrangements, so D is ~sqrt(2) larger than at the full size: "scaled" is D/sqrt(2) (under the null the chi2 is ~ its degrees of freedom whatever the sample size, so it needs no scaling)')
    H = {}
    for kind, lab in (('stealthy', False), ('fluid', True)):
        sel = np.nonzero(label == lab)[0]
        for j, s in enumerate(SIZES):
            vals = np.concatenate(per[s])
            arr = np.concatenate([np.full(len(per[s][i]), i) for i in range(n_arr)])
            hD = permks.halves_null(vals, arr, label == lab, None, NHALF, np.random.default_rng(31 + 7 * j + int(lab)))
            rr = np.random.default_rng(97 + 7 * j + int(lab))
            hX = np.empty(NHALF)
            for r in range(NHALF):
                lab_h = np.zeros(n_arr, bool)
                lab_h[rr.permutation(sel)[: len(sel) // 2]] = True
                hX[r] = permks.chi2_stat(cm[s][sel], lab_h[sel])
            H[(kind, s)] = (hD, hX)
            hs = hD / np.sqrt(2)
            out.append(f"{kind} d'={s:g}: D raw median {np.median(hD):.5f} (ratio to null median {np.median(hD) / np.median(PD[:, j]):.2f}); scaled D/sqrt2: median {np.median(hs):.5f}, "
                       f"95th {np.quantile(hs, 0.95):.5f}, share of splits with D/sqrt2 >= D_obs {np.mean(hs >= obs_D[j]):.4f} (raw, uncorrected {np.mean(hD >= obs_D[j]):.4f}); "
                       f"chi2 half-split: median {np.median(hX):.2f}, 95th {np.quantile(hX, 0.95):.2f}, share >= chi2_obs {np.mean(hX >= obs_X[j]):.4f}")
    # ---- ECDF difference for the figure
    grid = np.arange(-60, 60.01, 0.5)
    with open(Path(args.outdir, 'ks_exit_ecdf.tsv'), 'w') as f:
        f.write("# F_stealthy(dx) - F_fluid(dx) of the pooled grains that leave, per grain size d' (dx in physical units); ks_exit.py\n")
        f.write("# columns: dx " + ' '.join(f"d{s:g}" for s in SIZES) + '\n')
        cols = []
        for s in SIZES:
            a = np.sort(np.concatenate([per[s][i] for i in np.nonzero(~label)[0]]))
            b = np.sort(np.concatenate([per[s][i] for i in np.nonzero(label)[0]]))
            cols.append(np.searchsorted(a, grid, side='right') / len(a) - np.searchsorted(b, grid, side='right') / len(b))
        for k, g in enumerate(grid):
            f.write(f'{g:g} ' + ' '.join(f'{c[k]:.6f}' for c in cols) + '\n')
    np.savez(Path(args.outdir, 'ks_exit_null.npz'), sizes=SIZES, obs_D=obs_D, obs_X=obs_X, perm_D=PD, perm_X=PX,
             **{f'halves_D_{k}_{s:g}': v[0] for (k, s), v in H.items()})
    text = '\n'.join(out) + '\n'
    Path(args.outdir, 'ks_exit.txt').write_text(text)
    sys.stdout.write(text)
    return 0


if __name__ == '__main__':
    sys.exit(main())
