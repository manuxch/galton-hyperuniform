"""Two-sample KS and chi-square homogeneity with a permutation of the class label between arrangements.

Descriptive. The unit is the arrangement: the observations (traps, grains)
of one arrangement are not independent, so the class label is shuffled between arrangements, never between
observations, and the statistic is computed on the pooled observations of each class. The asymptotic
Kolmogorov distribution is not used for the p value.

Functions
  ks_perm(values, arr, label, strata, n_perm, rng)  D observed, D of every permutation, p value
  halves_null(values, arr, label, strata, ...)      D between random halves (arrangements) of one class
  chi2_perm(counts, label, ...)                     chi-square of the pooled histograms, same permutation

Conventions: `arr` is an integer arrangement index (0..n_arr-1) per observation; `label` is a boolean array
(n_arr,), True for the second class; `strata` an integer array (n_arr,) of blocks inside which the label is
shuffled (None: one block). The p value is (1 + #{D_perm >= D_obs}) / (1 + n_perm).
"""
import numpy as np


def shuffle_within(label, strata, rng):
    """A random permutation of `label` inside each stratum."""
    out = label.copy()
    for s in np.unique(strata):
        idx = np.nonzero(strata == s)[0]
        out[idx] = label[idx][rng.permutation(len(idx))]
    return out


class KS:
    """Exact two-sample KS statistic of pooled observations for a variable arrangement labelling."""

    def __init__(self, values, arr, n_arr):
        o = np.argsort(values, kind='stable')
        v = np.asarray(values)[o]
        self.arr = np.asarray(arr)[o]
        self.ends = np.nonzero(np.append(v[1:] != v[:-1], True))[0]   # last index of each tie group
        self.n_per_arr = np.bincount(arr, minlength=n_arr)

    def stat(self, label):
        nB = self.n_per_arr[label].sum()
        nA = self.n_per_arr.sum() - nB
        if nA == 0 or nB == 0:
            return np.nan
        w = np.where(label[self.arr], -1.0 / nB, 1.0 / nA)
        return np.abs(np.cumsum(w)[self.ends]).max()


def ks_perm(values, arr, label, strata=None, n_perm=20000, rng=None):
    rng = rng or np.random.default_rng(20261204)
    n_arr = len(label)
    strata = np.zeros(n_arr, int) if strata is None else strata
    ks = KS(values, arr, n_arr)
    d_obs = ks.stat(label)
    d_perm = np.array([ks.stat(shuffle_within(label, strata, rng)) for _ in range(n_perm)])
    p = (1 + np.sum(d_perm >= d_obs)) / (1 + n_perm)
    return d_obs, d_perm, p


def halves_null(values, arr, cls_mask, strata=None, n_rep=10000, rng=None):
    """D between two random halves of the arrangements of one class (cls_mask: bool (n_arr,)).
    Halves are balanced inside each stratum (odd strata: the extra arrangement goes to a random half)."""
    rng = rng or np.random.default_rng(1)
    n_arr = len(cls_mask)
    strata = np.zeros(n_arr, int) if strata is None else strata
    sel = np.nonzero(cls_mask)[0]
    # restrict the observations to the class
    keep = cls_mask[arr]
    remap = -np.ones(n_arr, int)
    remap[sel] = np.arange(len(sel))
    ks = KS(np.asarray(values)[keep], remap[arr[keep]], len(sel))
    st = strata[sel]
    out = np.empty(n_rep)
    for r in range(n_rep):
        lab = np.zeros(len(sel), bool)
        for s in np.unique(st):
            idx = np.nonzero(st == s)[0]
            perm = rng.permutation(idx)
            lab[perm[: (len(idx) + int(rng.integers(0, 2))) // 2]] = True
        out[r] = ks.stat(lab)
    return out


def chi2_stat(counts, label):
    """Pearson chi-square of homogeneity of the pooled histograms of the two classes.
    counts: (n_arr, n_bins) per-arrangement histograms; bins with no observation at all are dropped."""
    a = counts[~label].sum(axis=0).astype(float)
    b = counts[label].sum(axis=0).astype(float)
    t = a + b
    m = t > 0
    na, nb = a.sum(), b.sum()
    ea, eb = t[m] * na / (na + nb), t[m] * nb / (na + nb)
    return float(np.sum((a[m] - ea) ** 2 / ea + (b[m] - eb) ** 2 / eb))


def chi2_perm(counts, label, strata=None, n_perm=20000, rng=None):
    rng = rng or np.random.default_rng(20261204)
    strata = np.zeros(len(label), int) if strata is None else strata
    x_obs = chi2_stat(counts, label)
    x_perm = np.array([chi2_stat(counts, shuffle_within(label, strata, rng)) for _ in range(n_perm)])
    return x_obs, x_perm, (1 + np.sum(x_perm >= x_obs)) / (1 + n_perm)


def mc_se(p, n_perm):
    """Monte Carlo standard error of a permutation p value from n_perm random permutations."""
    return float(np.sqrt(p * (1 - p) / n_perm))


def provenance(files=(), p2d=None):
    """Header lines with the git hash of the repo (and whether the tree is dirty), the persistence2D version and
    commit (if p2d is given), and the sha256 of the given files (inputs and the scripts themselves)."""
    import hashlib
    import subprocess
    from pathlib import Path
    root = Path(__file__).resolve().parents[2]

    def run(*c, cwd=root):
        try:
            return subprocess.run(c, cwd=cwd, capture_output=True, text=True, check=True).stdout.strip()
        except Exception:
            return 'unknown'
    dirty = run('git', 'status', '--porcelain', '--untracked-files=no')
    lines = [f'# provenance: repository git {run("git", "rev-parse", "--short", "HEAD")}'
             f'{" (tracked files modified)" if dirty not in ("", "unknown") else ""}']
    if p2d:
        d = Path(p2d).expanduser().resolve().parents[1]
        v = run(str(Path(p2d).expanduser()), '--version')
        lines.append(f'# provenance: {v} (repo {d}, git {run("git", "rev-parse", "--short", "HEAD", cwd=d)})')
    for f in files:
        f = Path(f)
        lines.append(f'# provenance: sha256 {hashlib.sha256(f.read_bytes()).hexdigest()[:16]} {f.name}')
    return lines
