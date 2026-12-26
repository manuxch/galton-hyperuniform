"""Permutation tools for permutation tests of vector observables: vector statistics per pattern (g(r)) and
binned KS on a grid, with the class label permuted between arrangements.

Descriptive. Companion of permks.py. Unit of
resampling: the arrangement (pattern). The p value of a random-permutation test is (1 + #{T_perm >= T_obs}) / (1 + n_perm)
with a Monte Carlo error sqrt(p (1 - p) / n_perm); with an exact enumeration of all labellings it is #{T >= T_obs} / N
and has no Monte Carlo error.

Functions
  label_perms(n, nB, n_perm, rng)   random labellings (n_perm, n) with nB True per row
  label_all(n, nB)                  every labelling, C(n, nB) rows
  t_matrix(X, L)                    pooled-variance t of the class difference (B - A) per column of X, per labelling
  chi_and_max(T, cols)              sum of t^2 and max |t| over a set of columns
  binned_cdf(values_by_arr, edges)  per-arrangement counts <= each edge (cumulative), for a grid KS
  grid_ks(C, n_per_arr, L)          KS distance on the grid for every labelling (chunked)
  provenance(files)                 header lines: git hash, dirty flag, tracked state of the scripts, sha256
"""
import hashlib
import itertools
import subprocess
from pathlib import Path

import numpy as np


def label_perms(n, nB, n_perm, rng):
    """(n_perm, n) boolean labellings, each with exactly nB True, uniformly at random."""
    order = np.argsort(rng.random((n_perm, n)), axis=1)
    return order < nB          # the nB smallest random keys: a uniform random subset


def label_all(n, nB):
    """Every labelling with nB True out of n (C(n, nB) rows)."""
    idx = np.array(list(itertools.combinations(range(n), nB)), dtype=np.int32)
    L = np.zeros((len(idx), n), bool)
    L[np.arange(len(idx))[:, None], idx] = True
    return L


def t_matrix(X, L, welch=True):
    """Two-sample t of (mean_B - mean_A) for every column of X (n, nb) and every labelling (rows of L, (m, n) bool,
    True = class B). welch=True: each class contributes its own variance (s_A^2 / n_A + s_B^2 / n_B), so that the
    permutation test of the studentised statistic does not rely on equal variances; welch=False: pooled variance.
    A column whose variance is zero gets t = 0."""
    X = np.asarray(X, float)
    Lf = L.astype(float)
    nB = Lf.sum(1)[:, None]
    nA = X.shape[0] - nB
    sB = Lf @ X
    sB2 = Lf @ (X * X)
    tot, tot2 = X.sum(0)[None, :], (X * X).sum(0)[None, :]
    sA, sA2 = tot - sB, tot2 - sB2
    ssB = np.maximum(sB2 - sB * sB / nB, 0)
    ssA = np.maximum(sA2 - sA * sA / nA, 0)
    if welch:
        var = ssA / (nA * (nA - 1)) + ssB / (nB * (nB - 1))
    else:
        var = (ssA + ssB) / (nA + nB - 2) * (1 / nA + 1 / nB)
    se = np.sqrt(var)
    diff = sB / nB - sA / nA
    with np.errstate(divide='ignore', invalid='ignore'):
        t = np.where(se > 1e-12 * (np.abs(sB / nB) + np.abs(sA / nA) + 1e-300), diff / se, 0.0)
    return t


def chi_and_max(T, cols):
    """Sum of t^2 (a chi^2-like statistic with the covariance between columns ignored in the statistic and handled
    by the permutation) and the largest |t|, over the columns `cols` (index array or slice)."""
    Tc = T[:, cols]
    return (Tc * Tc).sum(1), np.abs(Tc).max(1)


def p_random(t_obs, t_null):
    return (1 + np.sum(t_null >= t_obs)) / (1 + len(t_null))


def fmt_p(p, n_perm):
    """A p value of a random-permutation test with its Monte Carlo error; if no permutation reached the observed
    value, the bound '< 1/(1 + n_perm)' (the p value is not zero)."""
    k = int(round(p * (1 + n_perm) - 1))
    if k <= 0:
        return f'< {1 / (1 + n_perm):.1e} (0 of {n_perm} permutations reach it)'
    return f'{p:.4f} +- {np.sqrt(p * (1 - p) / n_perm):.4f}'


def p_exact(t_obs, t_all):
    # tolerance for the equality of the observed labelling with its own value after floating-point summation
    return float(np.mean(t_all >= t_obs * (1 - 1e-12)))


def binned_cdf(values_by_arr, edges):
    """Per-arrangement counts of values <= each edge: array (n_arr, len(edges)). Evaluating the ECDF only at the
    edges is a grid version of the KS; its D is <= the exact D by at most the largest mass between two edges."""
    out = np.empty((len(values_by_arr), len(edges)), np.int32)
    for i, v in enumerate(values_by_arr):
        out[i] = np.searchsorted(np.sort(v), edges, side='right')
    return out


def grid_ks(C, n_per_arr, L, chunk=1000):
    """D = max over the grid of |F_A - F_B| for each labelling L (m, n_arr) of the arrangements, pooled
    observations of each class. C: (n_arr, n_edges) counts <= edge."""
    n_per_arr = np.asarray(n_per_arr, float)
    out = np.empty(len(L))
    Cf = np.asarray(C, float)
    for s in range(0, len(L), chunk):
        Lc = L[s:s + chunk]
        nB = Lc @ n_per_arr
        nA = n_per_arr.sum() - nB
        W = np.where(Lc, -1.0 / nB[:, None], 1.0 / nA[:, None])      # +1/N_A on class A, -1/N_B on class B
        out[s:s + chunk] = np.abs(W @ Cf).max(1)
    return out


def provenance(files=(), extra=()):
    """Header lines with the git hash of the repository (and whether tracked files are modified), the commit that
    last touched each script (or 'not tracked'), and the sha256 of the given files (inputs and the scripts)."""
    root = Path(__file__).resolve().parents[2]

    def run(*c):
        try:
            return subprocess.run(c, cwd=root, capture_output=True, text=True, check=True).stdout.strip()
        except Exception:
            return 'unknown'
    dirty = run('git', 'status', '--porcelain', '--untracked-files=no')
    lines = [f'# provenance: repository git {run("git", "rev-parse", "--short", "HEAD")}'
             f'{" (tracked files modified)" if dirty not in ("", "unknown") else ""}']
    for f in files:
        f = Path(f).resolve()
        h = hashlib.sha256(f.read_bytes()).hexdigest()[:16]
        try:
            rel = f.relative_to(root)
            last = run('git', 'log', '-1', '--format=%h', '--', str(rel))
            st = run('git', 'status', '--porcelain', '--', str(rel))
            if last in ('', 'unknown'):
                where = 'not tracked by git'
            elif st not in ('', 'unknown'):
                where = f'last commit {last}, modified since (the sha256 identifies this version)'
            else:
                where = f'identical to the version committed in {last}'
        except ValueError:
            where = 'outside the repository'
        lines.append(f'# provenance: sha256 {h} {f.name} ({where})')
    lines += [f'# provenance: {e}' for e in extra]
    return lines


def sha_of_files(paths):
    """One sha256 of a set of files (sorted by path): the hash of the lines 'sha256  relative-path'."""
    h = hashlib.sha256()
    for p in sorted(paths):
        h.update(f'{hashlib.sha256(Path(p).read_bytes()).hexdigest()}  {Path(p).name}\n'.encode())
    return h.hexdigest()[:16]
