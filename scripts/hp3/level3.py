#!/usr/bin/env python3
"""Persistent homology, level 3: the free space of an obstacle arrangement, filtered by the width of its throats.

    level3.py --output FILE [--jobs N]        # every arrangement of the analysis (development and validation sets)
    level3.py --file OBS                      # one arrangement, printed
    level3.py --selftest

Reference units (grain d = 1, R = 0.2), grain of the dense runs D = d' = 1.2. Pore graph: the Delaunay triangulation of the obstacle
centres, periodic in x (images at x -+ Lx; a triangle is kept once, by the image whose centroid lies in [0, Lx)). Pores are the
triangles; two pores are joined through the edge they share, a throat of free width w = |x_i - x_j| - 2R (for equal disks, the Delaunay
edges carry the narrowest passages between neighbouring pores). A grain of diameter s goes through a throat if w >= s.

Filtration: the free space reachable by a grain of diameter s is the graph of throats with w >= s; lowering s adds throats (a superlevel
filtration of the free space). Descriptors per arrangement (preregistered list), in units of D, over the pores farther
than MARGIN from the first and last obstacle row:
  s_c       vertical percolation threshold: the largest s for which a path of throats with w >= s joins the top margin to the bottom
            margin (the death of the H0 separation between top and bottom; the widest path, computed with union-find).
  blockable share of the passable throats (w >= D) narrower than 2 D: throats one grain at rest closes for the next.
  single    share of pores whose only passable downward exit (throat to a pore with a lower centroid) is blockable: pores one stuck
            grain turns into a dead end.
"""
import argparse
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.spatial import Delaunay

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
from hgpaths import RUNS  # noqa: E402
D, R = 1.2, 0.2
MARGIN = 3.0     # reference units: about 1.3 a, pores within it of the top or bottom row form the source and the sink
KEYS = ('s_c', 'blockable', 'single')


# ----------------------------------------------------------------------------- geometry

def pore_graph(p, lx):
    """Pores (centroids, (P, 2)) and throats (pore a, pore b, width) of the periodic Delaunay triangulation of p."""
    n = len(p)
    ext = np.vstack([p + [s * lx, 0.0] for s in (-1, 0, 1)])
    orig = np.tile(np.arange(n), 3)
    shift = np.repeat([-1, 0, 1], n)
    tri = Delaunay(ext)
    cen = ext[tri.simplices].mean(axis=1)

    def key(t):
        v = tri.simplices[t]
        o, s = orig[v], shift[v]
        ref = s[np.argmin(o)]
        return tuple(sorted(zip(o.tolist(), (s - ref).tolist())))

    pid, cent = {}, []
    for t in np.where((cen[:, 0] >= 0) & (cen[:, 0] < lx))[0]:
        pid[key(t)] = len(cent)
        cent.append(cen[t])
    throats = {}
    for t in np.where((cen[:, 0] >= 0) & (cen[:, 0] < lx))[0]:
        a = pid[key(t)]
        for k, u in enumerate(tri.neighbors[t]):
            if u < 0:
                continue
            ku = key(u)
            if ku not in pid:
                continue
            b = pid[ku]
            if a == b:
                continue
            v = np.delete(tri.simplices[t], k)          # the shared edge is opposite vertex k
            w = np.hypot(*(ext[v[0]] - ext[v[1]])) - 2 * R
            throats[(min(a, b), max(a, b))] = w
    th = np.array([(a, b, w) for (a, b), w in throats.items()])
    return np.array(cent), th[:, :2].astype(int), th[:, 2]


def widest_path(n, edges, w, src, snk):
    """Largest s such that edges with width >= s connect a node of src to a node of snk (union-find, widest first)."""
    parent = list(range(n + 2))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    top, bot = n, n + 1
    for i in src:
        parent[find(i)] = find(top)
    for i in snk:
        parent[find(i)] = find(bot)
    for k in np.argsort(-w):
        a, b = find(edges[k, 0]), find(edges[k, 1])
        if a != b:
            parent[a] = b
            if find(top) == find(bot):
                return float(w[k])
    return math.nan


def describe_points(p, lx):
    cent, edges, w = pore_graph(p, lx)
    y0, y1 = p[:, 1].min(), p[:, 1].max()
    src = np.where(cent[:, 1] > y1 - MARGIN)[0]
    snk = np.where(cent[:, 1] < y0 + MARGIN)[0]
    inner = (cent[:, 1] >= y0 + MARGIN) & (cent[:, 1] <= y1 - MARGIN)
    s_c = widest_path(len(cent), edges, w, src, snk) / D
    both_inner = inner[edges[:, 0]] & inner[edges[:, 1]]
    passable = (w >= D) & both_inner
    blockable = np.sum(passable & (w < 2 * D)) / max(np.sum(passable), 1)
    # downward exits of each inner pore through passable throats
    n_down = np.zeros(len(cent), int)
    n_down_block = np.zeros(len(cent), int)
    for (a, b), wi in zip(edges, w):
        if wi < D:
            continue
        lo, hi = (a, b) if cent[a, 1] < cent[b, 1] else (b, a)
        n_down[hi] += 1
        n_down_block[hi] += wi < 2 * D
    single = np.mean((n_down[inner] == 1) & (n_down_block[inner] == 1))
    return dict(s_c=s_c, blockable=float(blockable), single=float(single), pores=int(inner.sum()))


def read_points(path):
    lx, pts = None, []
    for line in open(path):
        if line.startswith('# Lx:'):
            lx = float(line.split()[2])
        elif not line.startswith('#') and line.strip():
            pts.append([float(v) for v in line.split()[:2]])
    return np.array(pts), lx


def describe(path):
    p, lx = read_points(path)
    return describe_points(p, lx)


# ----------------------------------------------------------------------------- arrangements of the analysis

def arrangements():
    """(set, class, index, path) of the analysis: those of the local analysis (B1, B1C, T3, T4) plus T5 and T6."""
    sys.path.insert(0, str(ROOT / 'scripts' / 'local'))
    import descriptors
    out = list(descriptors.arrangements())
    for st, arms in (('T5', ('blo', 'bhi')), ('T6', ('tlo', 'thi'))):
        for arm in arms:
            for f in sorted((RUNS / 'arrays' / st.lower() / arm).glob('*.obs')):
                out.append((st, arm, int(f.stem.split('_arr')[1][:3]), f))
    return out


def _one(a):
    return (*a[:3], describe(a[3]))


# ----------------------------------------------------------------------------- selftest

def selftest():
    ok = True
    # (1) triangular lattice, spacing L, periodic: every throat has width L - 2R; the pores of a long column all join
    for L, expect_block in ((1.5, None), (2.0, 1.0), (3.0, 0.0)):
        nx, ny = 20, 30
        h = L * math.sqrt(3) / 2
        p = np.array([[(i + 0.5 * (j % 2)) * L, j * h] for j in range(ny) for i in range(nx)])
        lx = nx * L
        cent, edges, w = pore_graph(p, lx)
        ok &= len(cent) == 2 * nx * (ny - 1)                       # 2 triangles per cell, no duplicate across the seam
        ok &= np.allclose(w, L - 2 * R)
        d = describe_points(p, lx)
        ok &= abs(d['s_c'] - (L - 2 * R) / D) < 1e-9
        if expect_block is not None:
            ok &= abs(d['blockable'] - expect_block) < 1e-12
        if L == 2.0:                                               # w = 1.6 in [D, 2D): every inner pore with one way down is single
            ok &= 0.4 < d['single'] < 0.6                          # half the triangles point up (one exit down), half down (two)
    # (2) a wall of close obstacles (gap 0.3 < D) across the channel stops percolation at its own width
    L = 3.0
    nx, ny = 12, 20
    h = L * math.sqrt(3) / 2
    p = np.array([[(i + 0.5 * (j % 2)) * L, j * h] for j in range(ny) for i in range(nx)])
    lx = nx * L
    wall = np.array([[x, 10 * h + 0.5 * L] for x in np.arange(0, lx, 2 * R + 0.3)])
    d = describe_points(np.vstack([p, wall]), lx)
    ok &= abs(d['s_c'] - 0.3 / D) < 1e-9
    # (3) a hole in that wall opens a path, no wider than the hole nor than the lattice throats (the passage between the hole's edge
    # obstacles and the lattice may be narrower)
    wall2 = wall[(wall[:, 0] < 10.0) | (wall[:, 0] > 10.0 + 2 * R + 1.5)]
    gapw = np.min(wall2[wall2[:, 0] > 10.0, 0]) - np.max(wall2[wall2[:, 0] < 10.0, 0]) - 2 * R
    d = describe_points(np.vstack([p, wall2]), lx)
    ok &= 1.0 < d['s_c'] <= min(gapw, L - 2 * R) / D + 1e-9
    print('selftest', 'passed' if ok else 'FAILED')
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--output')
    ap.add_argument('--file')
    ap.add_argument('--jobs', type=int, default=12)
    ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    if a.file:
        print(describe(a.file))
        return 0
    if not a.output:
        ap.error('--output, --file or --selftest')
    arr = arrangements()
    with ProcessPoolExecutor(a.jobs) as ex:
        rows = list(ex.map(_one, arr))
    lines = ["# HP level 3: free space of the bare arrangement at d' = 1.2 (reference units), per arrangement (scripts/hp3/level3.py)",
             '# columns: set class idx ' + ' '.join(KEYS) + ' pores']
    for s, c, i, d in rows:
        lines.append(f'{s} {c} {i} ' + ' '.join(f'{d[k]:.6g}' for k in KEYS) + f' {d["pores"]}')
    Path(a.output).write_text('\n'.join(lines) + '\n')
    print(f'{len(rows)} arrangements -> {a.output}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
