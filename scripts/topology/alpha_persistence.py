#!/usr/bin/env python3
"""Persistent homology of the alpha filtration of obstacle arrangements (exploratory, SciPy only).

    alpha_persistence.py --arrays ARRAYS_DIR --out OUT_DIR [-j N] [--selftest]

For every .obs file under ARRAYS_DIR (periodic_x) writes OUT_DIR/<sha256_body[:16]>.npz and
OUT_DIR/summary.dat (one row per arrangement).

Filtration. K_r is the alpha complex of the obstacle centres: a Delaunay simplex enters at the
radius of its smallest empty circumscribing disc (an edge at half its length if no other centre
lies in its diametral disc, otherwise with its first triangle; a triangle at its circumradius).
K_r has the homotopy type of the union of discs of radius r around the centres. With rho = R + d/2,
the union at r = rho is the region the centre of a grain cannot enter.

  H0  components of the union. All born at 0; they die at half the length of the edges of the
      minimum spanning tree. beta_0(rho): groups of obstacles linked by gaps a grain cannot pass.
  H1  loops, i.e. bounded components of the complement (holes). A hole dies at the circumradius of
      its largest Delaunay triangle (the largest empty disc inside) and is born at the value of
      the edge that closes it. Computed by duality: union-find over the Delaunay triangles in
      decreasing r, joining two triangles across an edge while the edge is absent (r < r_edge);
      at r_edge the hole with the smaller death is born (elder rule).

Periodic x: the pattern is replicated at x - Lx and x + Lx and a feature is kept when the
circumcentre of its death triangle (H1) or the midpoint of its edge (H0) has x in [0, Lx). The band
is open in y: features closer than --margin to y = 0 or Ly are dropped from the summaries.
Distance to the lattice. The triangular lattice of the same number density rho_O has spacing
a_t = (2 / (sqrt(3) rho_O))^(1/2) and a diagram that is one point repeated: per obstacle, one H0 point
(0, a_t/2) and two H1 points (a_t/2, a_t/sqrt(3)), one per triangle. W_2 is the order-2 Wasserstein
distance with the L-infinity ground metric (a point (b, d) is (d - b)/2 from the diagonal), and is
exact here (lattice_w2). Diagrams are extensive, so the summary reports the intensive
w2_h* = (W_2^2 / n)^(1/2), with n = rho_O times the window area. wasserstein() is the general
version (linear assignment) for any two small diagrams.

--selftest checks beta_0 - beta_1 against the Euler characteristic V - E + T of K_r on random sets,
the lattice diagram and wall radius, and lattice_w2 against wasserstein().
"""
import argparse
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.optimize import linear_sum_assignment
from scipy.sparse.csgraph import breadth_first_order, connected_components
from scipy.spatial import Delaunay, cKDTree

R_GRID = np.round(np.arange(0.0, 4.0001, 0.05), 4)


def read_obs(path):
    h, pts = {}, []
    for line in open(path):
        if line.startswith('#'):
            if ':' in line:
                k, v = line[1:].split(':', 1)
                h[k.strip()] = v.strip()
        elif line.strip():
            x, y = line.split()[:2]
            pts.append((float(x), float(y)))
    return h, np.array(pts)


def alpha_complex(P):
    """Delaunay triangles with their values, and edges (a, b, value, t1, t2); t2 = -1 on the hull."""
    tri = Delaunay(P)
    T, N = tri.simplices, tri.neighbors
    a, b, c = P[T[:, 0]], P[T[:, 1]], P[T[:, 2]]
    la, lb, lc = np.linalg.norm(b - c, axis=1), np.linalg.norm(c - a, axis=1), np.linalg.norm(a - b, axis=1)
    area = 0.5 * np.abs((b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0]))
    rt = la * lb * lc / np.maximum(4 * area, 1e-300)
    d = 2 * (a[:, 0] * (b[:, 1] - c[:, 1]) + b[:, 0] * (c[:, 1] - a[:, 1]) + c[:, 0] * (a[:, 1] - b[:, 1]))
    d = np.where(np.abs(d) < 1e-300, 1e-300, d)
    a2, b2, c2 = (a ** 2).sum(1), (b ** 2).sum(1), (c ** 2).sum(1)
    cc = np.column_stack([(a2 * (b[:, 1] - c[:, 1]) + b2 * (c[:, 1] - a[:, 1]) + c2 * (a[:, 1] - b[:, 1])) / d,
                          (a2 * (c[:, 0] - b[:, 0]) + b2 * (a[:, 0] - c[:, 0]) + c2 * (b[:, 0] - a[:, 0])) / d])
    edges = []
    for k in range(3):
        i, j = T[:, (k + 1) % 3], T[:, (k + 2) % 3]
        pk, pi, pj = P[T[:, k]], P[i], P[j]
        obtuse = ((pi - pk) * (pj - pk)).sum(1) < 0        # vertex k inside the diametral disc of (i, j)
        n = N[:, k]
        t = np.arange(len(T))
        keep = (n < 0) | (t < n)
        half = 0.5 * np.linalg.norm(pi - pj, axis=1)
        edges.append((i[keep], j[keep], half[keep], obtuse[keep], t[keep], n[keep], k * np.ones(keep.sum(), int)))
    i, j, half, obt, t1, t2, k1 = (np.concatenate(x) for x in zip(*edges))
    # the opposite vertex in the neighbour triangle
    obt2 = np.zeros(len(i), bool)
    inner = t2 >= 0
    tn = T[t2[inner]]
    opp = np.array([v[(v != p) & (v != q)][0] for v, p, q in zip(tn, i[inner], j[inner])]) if inner.any() else np.array([], int)
    if inner.any():
        po = P[opp]
        obt2[inner] = ((P[i[inner]] - po) * (P[j[inner]] - po)).sum(1) < 0
    gabriel = ~(obt | obt2)
    rmin = np.where(inner, np.minimum(rt[t1], rt[np.where(inner, t2, t1)]), rt[t1])
    re = np.where(gabriel, half, rmin)
    return T, rt, cc, i, j, re, t1, t2


def persistence(P):
    """H0 deaths with edge midpoints, and H1 (birth, death, circumcentre x, y) of a planar point set."""
    T, rt, cc, ei, ej, re, t1, t2 = alpha_complex(P)
    nt = len(T)
    outer = nt
    parent = np.arange(nt + 1)
    top = np.append(rt, np.inf)               # largest triangle value in the component
    arg = np.append(np.arange(nt), -1)        # its triangle

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    h1 = []
    for e in np.argsort(-re, kind='stable'):
        a, b = find(t1[e]), find(t2[e] if t2[e] >= 0 else outer)
        if a == b:
            continue
        if top[a] < top[b]:
            a, b = b, a                        # b is the younger hole: born here
        if top[b] > re[e] * (1 + 1e-12):
            h1.append((re[e], top[b], cc[arg[b], 0], cc[arg[b], 1]))
        parent[b] = a
    # H0: Kruskal on the edges in increasing value
    par0 = np.arange(len(P))

    def find0(x):
        while par0[x] != x:
            par0[x] = par0[par0[x]]
            x = par0[x]
        return x

    h0 = []
    for e in np.argsort(re, kind='stable'):
        a, b = find0(ei[e]), find0(ej[e])
        if a != b:
            par0[a] = b
            h0.append((re[e], 0.5 * (P[ei[e], 0] + P[ej[e], 0]), 0.5 * (P[ei[e], 1] + P[ej[e], 1])))
    return np.array(h0).reshape(-1, 3), np.array(h1).reshape(-1, 4), (len(P), re, rt)


def lattice_spacing(rho):
    return np.sqrt(2 / (np.sqrt(3) * rho))


def lattice_points(rho):
    """The H0 and H1 points of the triangular lattice of density rho (per obstacle: 1 and 2 copies)."""
    a = lattice_spacing(rho)
    return np.array([0.0, a / 2]), np.array([a / 2, a / np.sqrt(3)])


def _cost(D, x, p):
    dd = np.abs(D - x)
    return dd.max(1) if np.isinf(p) else (dd ** p).sum(1) ** (1 / p)


def _diag(D, p):
    return (D[:, 1] - D[:, 0]) * (0.5 if np.isinf(p) else 2 ** (1 / p - 1))


def lattice_w2(D, x0, n0, p=np.inf):
    """Exact W_2^2 between the finite diagram D (k x 2: birth, death) and n0 copies of the point x0.
    Each point of D goes to a copy of x0 or to the diagonal; matching it to a copy saves
    gain = diag(x)^2 + diag(x0)^2 - |x - x0|^2, and the copies are interchangeable, so the optimum
    takes the largest positive gains, at most n0 of them."""
    D = np.asarray(D, float).reshape(-1, 2)
    cd = _diag(D, p) ** 2
    c0 = _diag(x0[None, :], p)[0] ** 2
    gain = np.sort(cd + c0 - _cost(D, x0, p) ** 2)[::-1]
    k = min(int(n0), int((gain > 0).sum()))
    return cd.sum() + n0 * c0 - gain[:k].sum()


def wasserstein(X, Y, q=2, p=np.inf):
    """W_q^q between two finite diagrams by linear assignment on the (n + m) square cost matrix
    (points of X, then the diagonal copies of the points of Y)."""
    X, Y = np.asarray(X, float).reshape(-1, 2), np.asarray(Y, float).reshape(-1, 2)
    n, m = len(X), len(Y)
    C = np.zeros((n + m, m + n))
    C[:n, :m] = np.array([_cost(Y, x, p) for x in X]).reshape(n, m) ** q
    C[:n, m:] = np.inf
    C[np.arange(n), m + np.arange(n)] = _diag(X, p) ** q
    C[n:, :m] = np.inf
    C[n + np.arange(m), np.arange(m)] = _diag(Y, p) ** q
    r, c = linear_sum_assignment(C)
    return C[r, c].sum()


def periodic_persistence(P, Lx):
    """persistence() of P replicated at x -/+ Lx, keeping the features whose position is in [0, Lx)."""
    P3 = np.vstack([P + [-Lx, 0], P, P + [Lx, 0]])
    h0, h1, _ = persistence(P3)
    return h0[(h0[:, 1] >= 0) & (h0[:, 1] < Lx)], h1[(h1[:, 2] >= 0) & (h1[:, 2] < Lx)]


def triangular_lattice(rho, nx, ny, theta=0.0):
    """nx x ny triangular lattice of density rho in a periodic box (rows along x when theta = 0)."""
    a = lattice_spacing(rho)
    i, j = np.meshgrid(np.arange(nx), np.arange(ny), indexing='ij')
    P = np.column_stack([(i + 0.5 * (j % 2)).ravel() * a, j.ravel() * a * np.sqrt(3) / 2 + a])
    return P, nx * a, (ny + 1) * a * np.sqrt(3) / 2 + a


def selftest():
    rng = np.random.default_rng(3)
    for n in (30, 200, 1500):
        P = rng.uniform(0, 1, (n, 2)) * np.sqrt(n)
        h0, h1, (nv, re, rt) = persistence(P)
        assert len(h0) == n - 1
        for r in np.quantile(re, [0.05, 0.3, 0.5, 0.8, 0.97]):
            b0 = n - (h0[:, 0] <= r).sum()
            b1 = ((h1[:, 0] <= r) & (h1[:, 1] > r)).sum()
            chi = n - (re <= r).sum() + (rt <= r).sum()
            assert b0 - b1 == chi, (n, r, b0, b1, chi)
    # triangular lattice: a point diagram, W_2 = 0 to itself, wall at a_t/2
    rho = 0.2
    P, Lx, Ly = triangular_lattice(rho, 20, 24)
    P = P + rng.normal(0, 1e-9, P.shape)
    h0, h1 = periodic_persistence(P, Lx)
    x0, x1 = lattice_points(rho)
    y0, y1 = 3, Ly - 3
    w0 = h0[(h0[:, 2] > y0) & (h0[:, 2] < y1)]
    w1 = h1[(h1[:, 3] > y0) & (h1[:, 3] < y1)]
    assert np.allclose(w0[:, 0], x0[1], atol=1e-7) and np.allclose(w1[:, :2], x1, atol=1e-7)
    n = ((P[:, 1] > y0) & (P[:, 1] < y1)).sum()
    assert abs(len(w1) - 2 * n) <= 2 * 20 and abs(len(w0) - n) <= 20, (len(w0), len(w1), n)
    assert lattice_w2(w1[:, :2], x1, len(w1)) < 1e-10
    assert abs(wrap_radius(P, Lx) - lattice_spacing(rho) / 2) < 1e-6
    # lattice_w2 against the general assignment, both ground metrics
    for k in range(20):
        D = np.sort(rng.uniform(0.5, 2.5, (rng.integers(1, 40), 2)), axis=1)
        x = np.sort(rng.uniform(0.5, 2.5, 2))
        m = int(rng.integers(0, 40))
        for p in (np.inf, 2):
            a, b = lattice_w2(D, x, m, p), wasserstein(D, np.tile(x, (m, 1)), 2, p)
            assert abs(a - b) <= 1e-9 * max(1, b), (k, p, a, b)
    print('selftest passed: Euler characteristic at every tested r; lattice diagram, W_2 and wall radius; '
          'lattice_w2 = assignment on 40 random cases')


def clusters(P, Lx, Ly, rcut):
    """Groups of obstacles linked by centre distances below rcut (periodic x): label, size, x and y extent."""
    tree = cKDTree(np.column_stack([P[:, 0] % Lx, P[:, 1]]), boxsize=[Lx, 100 * Ly + 100])
    pairs = tree.query_pairs(rcut, output_type='ndarray')
    n = len(P)
    g = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n)).tocsr()
    g = g + g.T
    nc, lab = connected_components(g, directed=False)
    size = np.bincount(lab, minlength=nc)
    xu = P[:, 0] % Lx
    xu = xu.copy()
    done = np.zeros(n, bool)
    for s in range(n):
        if done[s]:
            continue
        order, pred = breadth_first_order(g, s, directed=False)
        done[order] = True
        for v in order[1:]:
            dx = (P[v, 0] - P[pred[v], 0] + 0.5 * Lx) % Lx - 0.5 * Lx
            xu[v] = xu[pred[v]] + dx
    xext = np.zeros(nc)
    yext = np.zeros(nc)
    for c in np.nonzero(size > 1)[0]:
        m = lab == c
        xext[c] = xu[m].max() - xu[m].min()
        yext[c] = P[m, 1].max() - P[m, 1].min()
    return lab, size, xext, yext


def wrap_radius(P, Lx, rmax=2.5):
    """Smallest r at which the union of discs of radius r contains a loop that winds around the
    periodic direction: a wall across the band. A grain of diameter d passes the arrangement only if
    R + d/2 is below it. Union-find over the pairs in increasing distance, carrying the winding number
    of each centre relative to its root; inf if no wall forms below rmax."""
    x = P[:, 0] % Lx
    tree = cKDTree(np.column_stack([x, P[:, 1]]), boxsize=[Lx, 1e6])
    pairs = tree.query_pairs(2 * rmax, output_type='ndarray')
    dx = x[pairs[:, 1]] - x[pairs[:, 0]]
    w = -np.round(dx / Lx).astype(int)                 # winding of the minimum-image step i -> j
    dist = np.hypot(dx + w * Lx, P[pairs[:, 1], 1] - P[pairs[:, 0], 1])
    parent = np.arange(len(P))
    pot = np.zeros(len(P), int)                        # winding from the node to its parent

    def find(i):
        path = []
        while parent[i] != i:
            path.append(i)
            i = parent[i]
        acc = 0
        for k in reversed(path):                       # compress, accumulating the winding to the root
            acc += pot[k]
            pot[k] = acc
            parent[k] = i
        return i

    for e in np.argsort(dist, kind='stable'):
        i, j = pairs[e]
        ri, rj = find(i), find(j)
        wi, wj = (pot[i] if i != ri else 0), (pot[j] if j != rj else 0)
        if ri == rj:
            if wi - wj - w[e] != 0:
                return 0.5 * dist[e]
        else:
            parent[rj] = ri
            pot[rj] = wi - wj - w[e]
    return np.inf


def one(task):
    path, out, margin, rho = task
    h, P = read_obs(path)
    Lx, Ly, N = float(h['Lx']), float(h['Ly']), len(P)
    h0, h1 = periodic_persistence(P, Lx)
    lab, size, xext, yext = clusters(P, Lx, Ly, 2 * rho)
    sha = h['sha256_body']
    b0 = np.array([N - (h0[:, 0] <= r).sum() for r in R_GRID]) / N
    b1 = np.array([((h1[:, 0] <= r) & (h1[:, 1] > r)).sum() for r in R_GRID]) / N
    np.savez_compressed(Path(out) / f'{sha[:16]}.npz', h0=h0.astype(np.float32), h1=h1.astype(np.float32),
                        cluster=lab.astype(np.int32), cluster_size=size.astype(np.int32),
                        cluster_xext=xext.astype(np.float32), cluster_yext=yext.astype(np.float32),
                        beta0=b0, beta1=b1)
    w = h1[(h1[:, 3] >= margin) & (h1[:, 3] <= Ly - margin)]
    w0 = h0[(h0[:, 2] >= margin) & (h0[:, 2] <= Ly - margin)]
    area = Lx * (Ly - 2 * margin)
    n_lat = N / (Lx * Ly) * area
    x0, x1 = lattice_points(N / (Lx * Ly))
    w2 = [np.sqrt(lattice_w2(np.column_stack([np.zeros(len(w0)), w0[:, 0]]), x0, round(n_lat)) / n_lat),
          np.sqrt(lattice_w2(w[:, :2], x1, round(2 * n_lat)) / n_lat)]
    d, b = w[:, 1], w[:, 0]
    q = np.quantile(d, [0.5, 0.9, 0.99])
    vals = [len(w) / area, d.mean(), d.std(), q[0], q[1], q[2], d.max(), (d - b).mean(), ((d - b) ** 2).sum() / area,
            (d > rho).sum() / area, ((b <= rho) & (d > rho)).sum() / area, (d > 2.0).sum() / area,
            h0[:, 0].mean(), h0[:, 0].std(), (h0[:, 0] < rho).sum() / N,
            len(size) / N, (size.astype(float) ** 2).sum() / N, size.max(), (size[size >= 3].sum()) / N,
            xext.max(), wrap_radius(P, Lx)] + w2
    return f'{sha} {h.get("class")} {Lx:g} {N} ' + ' '.join(f'{v:.6g}' for v in vals)


COLUMNS = ('sha256_body class Lx N h1_density h1_death_mean h1_death_sd h1_death_q50 h1_death_q90 h1_death_q99 '
           'h1_death_max h1_pers_mean h1_pers2_density pores_density cages_density big_holes_density '
           'h0_death_mean h0_death_sd blocked_edges_per_obstacle clusters_per_obstacle cluster_weighted_size '
           'cluster_max_size frac_in_clusters_ge3 cluster_max_xext wall_radius w2_h0 w2_h1')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--arrays')
    ap.add_argument('--out')
    ap.add_argument('--grain', type=float, default=1.0)
    ap.add_argument('--margin', type=float, default=3.0)
    ap.add_argument('-j', type=int, default=os.cpu_count())
    ap.add_argument('--selftest', action='store_true')
    args = ap.parse_args()
    if args.selftest:
        selftest()
        return
    files, seen = [], set()
    for f in sorted(Path(args.arrays).rglob('*.obs')):
        h = {}
        for line in open(f):
            if not line.startswith('#'):
                break
            if ':' in line:
                k, v = line[1:].split(':', 1)
                h[k.strip()] = v.strip()
        if h.get('boundary') == 'periodic_x' and h.get('sha256_body') not in seen:
            seen.add(h['sha256_body'])
            files.append((f, float(h['R'])))
    Path(args.out).mkdir(parents=True, exist_ok=True)
    tasks = [(f, args.out, args.margin, R + 0.5 * args.grain) for f, R in files]
    with ProcessPoolExecutor(args.j) as ex:
        rows = list(ex.map(one, tasks, chunksize=4))
    with open(Path(args.out) / 'summary.dat', 'w') as f:
        f.write(f'# alpha_persistence.py --arrays {args.arrays} --grain {args.grain} --margin {args.margin}\n'
                f'# densities per unit area of the window [0, Lx) x [margin, Ly - margin]; lengths in d\n'
                f'# columns: {COLUMNS}\n' + '\n'.join(rows) + '\n')
    print(f'{len(rows)} arrangements -> {args.out}')


if __name__ == '__main__':
    main()
