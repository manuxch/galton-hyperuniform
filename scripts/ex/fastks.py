"""Exact two-sample KS and chi-square of pooled observations for many labellings of the arrangements at once. Same statistic as scripts/ks/permks.KS, but the label
matrix is processed in batches with BLAS instead of one cumsum per labelling.

D(label) = max_g | sum_i cum[g, i] * w_i |, with cum[g, i] the number of observations of arrangement i that are <= the value
of tie group g, w_i = 1/nA for the arrangements of class A and -1/nB for those of class B (n = observations of the class).
"""
import numpy as np


def cum_matrix(values, arr, n_arr):
    """(n_groups, n_arr) cumulative counts at the last element of every group of tied values."""
    o = np.argsort(values, kind='stable')
    v = np.asarray(values)[o]
    a = np.asarray(arr)[o]
    ends = np.nonzero(np.append(v[1:] != v[:-1], True))[0]
    cum = np.zeros((len(v), n_arr), np.float64)
    cum[np.arange(len(v)), a] = 1.0
    cum = np.cumsum(cum, axis=0)[ends]
    return cum, np.bincount(arr, minlength=n_arr).astype(float)


def ks_labels(cum, n_per_arr, labels, batch=256):
    """D for every row of `labels` (n_lab, n_arr) bool (True = class B)."""
    labels = np.atleast_2d(labels)
    out = np.empty(len(labels))
    for s in range(0, len(labels), batch):
        L = labels[s:s + batch].astype(float)
        nB = L @ n_per_arr
        nA = n_per_arr.sum() - nB
        W = ((1.0 - L) / nA[:, None] - L / nB[:, None]).T          # (n_arr, b)
        out[s:s + batch] = np.abs(cum @ W).max(axis=0)
    return out


def ecdf_diff_labels(cnt_grid, n_per_arr, labels):
    """F_A - F_B on a grid for every labelling; cnt_grid (n_arr, G) = number of observations of each arrangement <= grid point."""
    L = np.atleast_2d(labels).astype(float)
    nB = L @ n_per_arr
    nA = n_per_arr.sum() - nB
    return ((1.0 - L) @ cnt_grid) / nA[:, None] - (L @ cnt_grid) / nB[:, None]


def chi2_labels(counts, labels):
    """Pearson chi-square of homogeneity of the pooled histograms of the two classes for every labelling.
    counts (n_arr, n_bins); bins with no observation at all are dropped (as permks.chi2_stat)."""
    keep = counts.sum(axis=0) > 0
    c = counts[:, keep].astype(float)
    L = np.atleast_2d(labels).astype(float)
    B = L @ c
    A = (1.0 - L) @ c
    T = A + B
    nA = A.sum(axis=1, keepdims=True)
    nB = B.sum(axis=1, keepdims=True)
    eA = T * nA / (nA + nB)
    eB = T * nB / (nA + nB)
    return ((A - eA) ** 2 / eA + (B - eB) ** 2 / eB).sum(axis=1)
