#!/usr/bin/env python3
"""Exit distribution of the Keppler board against the published experiment (Supplementary Information, Sect. S1).

    analyze.py [--runs runs/keppler] [--outdir data/keppler] [--experiment FILE]

Reads bins.dat of the runs of scripts/keppler/run.sh (the bin in which each grain comes to rest) and Table 1 of Keppler, Bercesi and Toth, J. Eng. Mech.
152(4), 04026003 (2026): pile height in each of the 16 bins, 10 repetitions of 1000 grains. The heights are turned into fractions of grains by dividing by
their sum over the bins. That table is not distributed (data/keppler/README.md says how to supply it); without it the profile of the experiment is kept from the tracked
data/keppler/profile.tsv and only the simulated columns are recomputed.

Writes profile.tsv (percentage of grains per bin, mean and standard error over 10 repetitions: experiment, base configuration and its four variants) and
comparison.txt:
  moments    of the bin index i = 1 ... 16: standard deviation, kurtosis m4 / sd^4, share of the three outermost bins on each side; delete-one jackknife
             errors over the repetitions
  profile    T = sum over bins of (difference of means)^2 / (sum of the squared standard errors); p from 20000 permutations of the repetitions
  bins 2-15  largest and mean absolute difference (percentage points), number of bins within two standard errors, chi-square over the 14 bins, ratio of the
             standard deviations of the distributions restricted to these bins
"""
import argparse
import os
import sys
from pathlib import Path

import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import hgpaths  # noqa: E402

NB, BIN = 16, np.arange(1.0, 17.0)
SEEDS = {'base': 10001, 'narrow': 20101, 'wide': 20111, 'pour2': 20201, 'pour20': 20301}


def fractions(runs, name):
    """(16, 10) fractions of grains per bin of rest and repetition."""
    out = []
    for s in range(SEEDS[name], SEEDS[name] + 10):
        a = np.loadtxt(Path(runs, name, f's{s}', 'bins.dat'))
        if len(a) != 1000 or a[:, 4].min() < 0:
            raise SystemExit(f'{name} s{s}: not every grain came to rest in a bin')
        out.append(np.bincount(a[:, 4].astype(int), minlength=NB) / 1000)
    return np.array(out).T


def moments(p):
    p = p / p.sum()
    m = p @ BIN
    v = p @ (BIN - m) ** 2
    return np.array([np.sqrt(v), p @ (BIN - m) ** 4 / v ** 2, p[:3].sum() + p[-3:].sum()])


def jackknife(f):
    n = f.shape[1]
    q = np.array([moments(np.delete(f, k, axis=1).mean(1)) for k in range(n)])
    return moments(f.mean(1)), np.sqrt((n - 1) / n * ((q - q.mean(0)) ** 2).sum(0))


def mean_se(f):
    return f.mean(1), f.std(1, ddof=1) / np.sqrt(f.shape[1])


def profile_test(e, s, n_perm=20000, seed=11):
    f, ne = np.concatenate([e, s], axis=1), e.shape[1]

    def T(i):
        (a, sa), (b, sb) = mean_se(f[:, i[:ne]]), mean_se(f[:, i[ne:]])
        return ((a - b) ** 2 / (sa ** 2 + sb ** 2)).sum()
    rng, t = np.random.default_rng(seed), T(np.arange(f.shape[1]))
    return t, (1 + sum(T(rng.permutation(f.shape[1])) >= t for _ in range(n_perm))) / (n_perm + 1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--runs', type=Path, default=hgpaths.RUNS / 'keppler')
    ap.add_argument('--outdir', type=Path, default=hgpaths.DATA / 'keppler')
    ap.add_argument('--experiment', type=Path, default=Path(os.environ.get('HG_KEPPLER_DATA', hgpaths.ROOT / 'data/keppler')) / 'keppler2026_table1.dat')
    a = ap.parse_args()
    sim = {n: fractions(a.runs, n) for n in SEEDS}
    a.outdir.mkdir(parents=True, exist_ok=True)
    if a.experiment.exists():
        h = np.loadtxt(a.experiment)[:, 1:]
        exp = h / h.sum(0)
        e_mean, e_se = mean_se(exp)
    else:
        print(f'notice: {a.experiment} not found (the published table is not distributed); see data/keppler/README.md')
        exp, (e_mean, e_se) = None, np.loadtxt(hgpaths.ROOT / 'data/keppler/profile.tsv')[:, 1:3].T / 100
    cols = [e_mean, e_se] + [c for n in SEEDS for c in mean_se(sim[n])]
    head = ('scripts/keppler/analyze.py: percentage of grains per bin, mean and standard error over 10 repetitions of 1000 grains\n'
            'experiment: from Table 1 of Keppler et al., J. Eng. Mech. 152(4), 04026003 (2026)\n'
            'columns: bin experiment se ' + ' '.join(f'{n} se' for n in SEEDS))
    np.savetxt(a.outdir / 'profile.tsv', np.column_stack([BIN, 100 * np.array(cols).T]), fmt=['%2d'] + ['%.4f'] * len(cols), delimiter='\t', header=head)
    if exp is None:
        return
    out = ['# scripts/keppler/analyze.py: exit distribution of the Keppler board, simulation against experiment',
           '# moments of the bin index (delete-one jackknife errors): set sd se kurtosis se share_outer_bins se']
    m = {n: jackknife(f) for n, f in {'experiment': exp, **sim}.items()}
    out += [f'moments {n} ' + ' '.join(f'{v:.4f} {s:.4f}' for v, s in zip(*q)) for n, q in m.items()]
    out.append('# profile over the 16 bins: set T p (20000 permutations)')
    out += ['profile {} {:.2f} {:.5f}'.format(n, *profile_test(exp, f)) for n, f in sim.items()]
    out.append('# bins 2-15: set largest_difference(pp) in_bin mean_abs_difference(pp) bins_within_2se chi2 p sd_ratio(sim/exp)')
    inner = slice(1, 15)
    for n, f in sim.items():
        s_mean, s_se = mean_se(f)
        d, se = (s_mean - e_mean)[inner], np.hypot(s_se, e_se)[inner]
        chi2 = ((d / se) ** 2).sum()
        restricted = [moments(np.where((BIN > 1) & (BIN < 16), p, 0.0))[0] for p in (s_mean, e_mean)]
        out.append(f'inner {n} {100 * d[np.abs(d).argmax()]:+.3f} {np.abs(d).argmax() + 2} {100 * np.abs(d).mean():.3f} {(np.abs(d) < 2 * se).sum()} '
                   f'{chi2:.1f} {stats.chi2.sf(chi2, 14):.4f} {restricted[0] / restricted[1]:.4f}')
    text = '\n'.join(out) + '\n'
    (a.outdir / 'comparison.txt').write_text(text)
    sys.stdout.write(text)


if __name__ == '__main__':
    main()
