"""Shared definitions of the EX analysis (descriptive): grouping of the grains by (class, rate, arrangement)
and the arrangement-level statistics. The unit of the analysis is the ARRANGEMENT: the 5 seeds of one arrangement are
pooled first (about 9800 exited grains), then the 10 stealthy and 10 fluid arrangements are compared."""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / 'ks'))
import ex_load  # noqa: E402
import permks  # noqa: E402

CLASSES = ex_load.CLASSES
RATES = ex_load.RATES
RATE_TAG = {RATES[0]: 'low', RATES[1]: 'mid', RATES[2]: 'high'}
NARR = ex_load.N_ARR

# binnings of the chi-square (fixed before any permutation): dx as the study of S1 (1-unit bins, -90..90, two overflow
# bins); t_exit in log10(t) bins of 0.02 from 1.6 to 4.4 (t = 40 ... 25000) with two overflow bins.
DX_EDGES = np.arange(-90.0, 90.0001, 1.0)
LT_EDGES = np.arange(1.6, 4.4001, 0.02)
MIN_POOLED = 20


def grouped(D, state=False):
    """G[(cls, rate)] = dict of per-arrangement lists (index = arrangement 0..9): dx, t (exited grains of the 5 seeds),
    n_total, n_exit, n_pile (needs add_state)."""
    G = {}
    for cls in CLASSES:
        for rate in RATES:
            g = dict(dx=[], t=[], n_total=np.zeros(NARR, int), n_exit=np.zeros(NARR, int), n_pile=np.zeros(NARR, int),
                     dx_trap=[])
            for a in range(NARR):
                rr = [r for r in D['runs'] if r['cls'] == cls and r['rate'] == rate and r['arr'] == a]
                assert len(rr) == ex_load.N_SEED
                ex = [r['dx_inj'][~r['trapped']] for r in rr]
                g['dx'].append(np.concatenate(ex))
                g['t'].append(np.concatenate([r['t_exit'][~r['trapped']] for r in rr]))
                g['dx_trap'].append(np.concatenate([r['dx_inj'][r['trapped']] for r in rr]))
                g['n_total'][a] = sum(len(r['id']) for r in rr)
                g['n_exit'][a] = sum(int((~r['trapped']).sum()) for r in rr)
                if state:
                    g['n_pile'][a] = sum(int(r['pile'].sum()) for r in rr)
            G[(cls, rate)] = g
    return G


# ---- arrangement-level statistics (one number per arrangement) --------------------------------------------------
ARR_STATS = ['mean_dx', 'logsd_dx', 'transm', 'mean_logt', 'sd_logt']


def arr_stat(g, name):
    """Vector over the 10 arrangements of the statistic `name` for a grouped dict g."""
    if name == 'mean_dx':
        return np.array([x.mean() for x in g['dx']])
    if name == 'logsd_dx':
        return np.array([np.log(x.std(ddof=1)) for x in g['dx']])
    if name == 'transm':
        return g['n_exit'] / g['n_total']
    if name == 'mean_logt':
        return np.array([np.log(t).mean() for t in g['t']])
    if name == 'sd_logt':
        return np.array([np.log(t).std(ddof=1) for t in g['t']])
    raise KeyError(name)


def welch_t(x, y):
    """|Welch t| between two samples of arrangement-level values."""
    vx, vy = x.var(ddof=1) / len(x), y.var(ddof=1) / len(y)
    return abs(x.mean() - y.mean()) / np.sqrt(vx + vy)


_ALL_ASSIGN = None


def all_assignments(n=20, k=10):
    """Boolean matrix (C(n,k), n): every assignment of k 'fluid' labels (True) among n arrangements (cached)."""
    global _ALL_ASSIGN
    if _ALL_ASSIGN is None:
        import itertools
        comb = np.array(list(itertools.combinations(range(n), k)), dtype=np.int8)
        M = np.zeros((len(comb), n), bool)
        np.put_along_axis(M, comb.astype(np.int64), True, axis=1)
        _ALL_ASSIGN = M
    return _ALL_ASSIGN


def welch_t_assign(v, M):
    """|Welch t| of the 20 values v for every row of the label matrix M (True = second group), vectorised."""
    v = np.asarray(v, float)
    n2 = M.sum(axis=1).astype(float)
    n1 = M.shape[1] - n2
    s2 = M @ v
    ss2 = M @ (v * v)
    s1 = v.sum() - s2
    ss1 = (v * v).sum() - ss2
    m1, m2 = s1 / n1, s2 / n2
    v1 = (ss1 - n1 * m1 ** 2) / (n1 - 1)
    v2 = (ss2 - n2 * m2 ** 2) / (n2 - 1)
    return np.abs(m1 - m2) / np.sqrt(v1 / n1 + v2 / n2)


def holm(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    adj = np.empty_like(p)
    run = 0.0
    for rank, i in enumerate(o):
        run = max(run, min(1.0, (len(p) - rank) * p[i]))
        adj[i] = run
    return adj


def merge_bins(pooled, minc=MIN_POOLED):
    """Group index of each bin: adjacent bins merged until each group has >= minc pooled counts (left to right, the
    remainder joins the last group). Same rule as scripts/ks/ks_exit.py."""
    g, acc, cur = np.zeros(len(pooled), int), 0, 0
    for i, c in enumerate(pooled):
        g[i] = cur
        acc += c
        if acc >= minc:
            cur, acc = cur + 1, 0
    if acc and cur > 0:
        g[g == cur] = cur - 1
    return g


def counts_with_overflow(x, edges):
    h = np.histogram(x, edges)[0]
    return np.concatenate([[np.sum(x < edges[0])], h, [np.sum(x > edges[-1])]]).astype(int)
