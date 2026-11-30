#!/usr/bin/env python3
"""Persistent homology, level 2: the effective arrangement left by a dense run (obstacles plus the grains trapped in V traps), against
the bare arrangement.

    level2.py --runs DIR [DIR ...] --output FILE [--obstacles DIR ...] [--jobs N]
    level2.py --selftest

Frame of the simulation: grain diameter 1, obstacles of the radius the file declares (R = 0.2 / d' for the arrangements scaled to d'),
periodic in x. Bodies: the obstacles (y shifted to the obstacle band of the run) and the PRIMARY trapped grains, those whose free gap to
at least two obstacles is below TOUCH: the grains held by a V trap, which make the arrangement the later grains see. Grains resting on
other trapped grains (the piles) are left out, so that no descriptor counts the piles it is compared with.

Filtration: the flag complex of the free gaps g_ij = |x_i - x_j| - r_i - r_j (minimum image in x; negative gaps of touching bodies count
as 0); an edge enters at g_ij, a triangle at its longest edge. At s = 1 (a grain's diameter) two bodies joined by an edge leave no
passage for a grain: an H0 component at s = 1 is an impassable cluster, an H1 class alive at s = 1 a closed cell no grain enters.
GUDHI SimplexTree, dimension 2, up to S_MAX.

Descriptors per run (E: effective arrangement, A: bare arrangement; preregistered list):
  wall    mean, over primary grains, of the number of obstacles in the impassable cluster (E, s = 1) the grain belongs to.
  width   mean, over primary grains, of the horizontal extent (in grain diameters) of that cluster.
  cells   (H1 classes of E alive at s = 1) - (those of A), per primary grain: cells the trapped grains close.
Also reported, not tested: n_prim, n_trapped, the share of trapped grains that are primary, and wall/width/cells-type counts of A.
"""
import argparse
import math
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
from hgpaths import RUNS  # noqa: E402
sys.path.insert(0, str(ROOT / 'scripts' / 'b1'))
import flow  # noqa: E402

S_MAX = 1.5      # filtration range (grain diameters)
S_WALL = 1.0     # a grain does not pass a gap below its diameter
TOUCH = 0.02     # free gap below which a grain touches an obstacle


# ----------------------------------------------------------------------------- geometry

def gaps(pts, rad, lx, s_max):
    """Edges (i, j, gap) with gap <= s_max, minimum image in x."""
    y0 = pts[:, 1].min() - 10.0
    q = np.column_stack([np.mod(pts[:, 0], lx), pts[:, 1] - y0])
    tree = cKDTree(q, boxsize=[lx, 1e9])
    cut = 2 * rad.max() + s_max
    pairs = tree.query_pairs(cut, output_type='ndarray')
    if len(pairs) == 0:
        return np.zeros((0, 2), int), np.zeros(0)
    dx = q[pairs[:, 0], 0] - q[pairs[:, 1], 0]
    dx -= lx * np.round(dx / lx)
    dy = q[pairs[:, 0], 1] - q[pairs[:, 1], 1]
    g = np.hypot(dx, dy) - rad[pairs[:, 0]] - rad[pairs[:, 1]]
    keep = g <= s_max
    return pairs[keep], np.maximum(g[keep], 0.0)


def betti1_alive(n, edges, g, s):
    """Number of H1 classes of the flag complex alive at s (born at or below s, dying after s)."""
    try:
        import gudhi
    except ImportError:
        raise SystemExit('level2.py needs the gudhi Python module for the "cells" descriptor (pip install gudhi==3.13.0)')
    st = gudhi.SimplexTree()
    for i in range(n):
        st.insert([i], 0.0)
    for (i, j), v in zip(edges, g):
        st.insert([int(i), int(j)], float(v))
    st.expansion(2)
    st.persistence(homology_coeff_field=2, persistence_dim_max=False)
    return sum(1 for b, d in st.persistence_intervals_in_dimension(1) if b <= s < d)


def clusters(n, edges, g, s):
    """Labels of the components of the graph of edges with gap below s."""
    m = g < s
    a = coo_matrix((np.ones(m.sum()), (edges[m, 0], edges[m, 1])), shape=(n, n))
    return connected_components(a, directed=False)[1]


def extent(x, lx):
    """Horizontal extent of a set of periodic x: lx minus the largest empty arc."""
    if len(x) < 2:
        return 0.0
    xs = np.sort(np.mod(x, lx))
    arcs = np.diff(np.concatenate([xs, [xs[0] + lx]]))
    return float(lx - arcs.max())


def describe(obs, r_obs, grains, lx):
    """Descriptors of one effective arrangement: obs (N, 2) obstacle centres, grains (M, 2) trapped grain centres (diameter 1)."""
    rad_o = np.full(len(obs), r_obs)
    # primary grains: touching at least two obstacles
    to = cKDTree(np.column_stack([np.mod(obs[:, 0], lx), obs[:, 1] - obs[:, 1].min() + 10]), boxsize=[lx, 1e9])
    gq = np.column_stack([np.mod(grains[:, 0], lx), grains[:, 1] - obs[:, 1].min() + 10])
    near = to.query_ball_point(gq, r_obs + 0.5 + TOUCH) if len(grains) else []
    prim = np.array([len(v) >= 2 for v in near], bool)
    pg = grains[prim]
    pts = np.vstack([obs, pg]) if len(pg) else obs
    rad = np.concatenate([rad_o, np.full(len(pg), 0.5)])
    e_e, g_e = gaps(pts, rad, lx, S_MAX)
    e_a, g_a = gaps(obs, rad_o, lx, S_MAX)
    out = dict(n_trapped=len(grains), n_prim=int(prim.sum()), share_prim=float(prim.mean()) if len(grains) else math.nan)
    lab = clusters(len(pts), e_e, g_e, S_WALL)
    n_o = len(obs)
    if len(pg):
        is_obs = np.arange(len(pts)) < n_o
        counts = np.bincount(lab[is_obs], minlength=lab.max() + 1)
        gl = lab[n_o:]
        out['wall'] = float(counts[gl].mean())
        ext = {c: extent(pts[lab == c, 0], lx) for c in np.unique(gl)}
        out['width'] = float(np.mean([ext[c] for c in gl]))
        b_e, b_a = betti1_alive(len(pts), e_e, g_e, S_WALL), betti1_alive(n_o, e_a, g_a, S_WALL)
        out['cells'] = (b_e - b_a) / len(pg)
        out['cells_A'] = b_a / n_o
    else:
        out.update(wall=math.nan, width=math.nan, cells=math.nan, cells_A=math.nan)
    lab_a = clusters(n_o, e_a, g_a, S_WALL)
    out['wall_A'] = float(np.mean(np.bincount(lab_a)[lab_a]))   # mean cluster size seen by an obstacle, bare arrangement
    return out


# ----------------------------------------------------------------------------- runs

def obstacle_index(dirs):
    idx = {}
    for top in dirs:
        for f in Path(top).rglob('*.obs'):
            with open(f) as fh:
                for line in fh:
                    if not line.startswith('#'):
                        break
                    if line.startswith('# sha256_body:'):
                        idx[line.split()[2]] = f
                        break
    return idx


def read_obs(path):
    lx, r, pts = None, None, []
    for line in open(path):
        if line.startswith('# Lx:'):
            lx = float(line.split()[2])
        elif line.startswith('# R:'):
            r = float(line.split()[2])
        elif not line.startswith('#') and line.strip():
            pts.append([float(v) for v in line.split()[:2]])
    return np.array(pts), lx, r


def read_state(path):
    head, rows = {}, []
    for line in open(path):
        if line.startswith('#'):
            m = re.match(r'# (\w+): (.*)', line)
            if m:
                head[m[1]] = m[2].strip()
        elif line.strip():
            rows.append(line.split())
    a = np.array(rows, float)
    return head, a[a[:, 3] == 1][:, 4:6]


def one(args):
    rd, obs_path = args
    p = flow.read_params(rd / 'params.in')
    cls, d, idx, rate = flow.describe(p, rd.name)
    head, grains = read_state(rd / 'state.dat')
    obs, lx, r = read_obs(obs_path)
    band = re.search(r'obstacle band: y in \[([\d.eE+-]+), ([\d.eE+-]+)\)', (rd / 'log.out').read_text())
    obs = obs + np.array([0.0, float(band[1])])
    row = dict(set=rd.parents[1].name, cls=cls, d=d, idx=idx, rate=rate)
    row.update(describe(obs, r, grains, lx))
    return row


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--runs', nargs='+')
    ap.add_argument('--output')
    ap.add_argument('--obstacles', nargs='*', default=[str(RUNS / 'bundles'), str(RUNS / 'arrays')])
    ap.add_argument('--d', type=float, default=1.2, help="only runs at this d'")
    ap.add_argument('--jobs', type=int, default=8)
    ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    if not a.runs or not a.output:
        ap.error('--runs and --output are required')
    index = obstacle_index(a.obstacles)
    tasks = []
    for top in a.runs:
        for rd in sorted(Path(top).glob('*/')):
            if not (rd / 'state.dat').exists() or not (rd / 'params.in').exists():
                continue
            p = flow.read_params(rd / 'params.in')
            if abs(flow.describe(p, rd.name)[1] - a.d) > 1e-9 or 'feed_rate' not in p:
                continue
            sha = next(l.split()[2] for l in open(rd / 'state.dat') if l.startswith('# obstacle_sha256_body:'))
            if sha not in index:
                raise SystemExit(f'{rd}: obstacle file with sha256_body {sha} not found under {a.obstacles}')
            tasks.append((rd, index[sha]))
    with ProcessPoolExecutor(a.jobs) as ex:
        rows = list(ex.map(one, tasks, chunksize=4))
    keys = ['set', 'cls', 'd', 'idx', 'rate', 'n_trapped', 'n_prim', 'share_prim', 'wall', 'width', 'cells', 'wall_A', 'cells_A']
    lines = ['# HP level 2 per run (scripts/hp2/level2.py)', '# columns: ' + ' '.join(keys)]
    for r in rows:
        lines.append(' '.join(f'{r[k]:.6g}' if isinstance(r[k], float) else str(r[k]) for k in keys))
    Path(a.output).write_text('\n'.join(lines) + '\n')
    print(f'{len(rows)} runs -> {a.output}')
    return 0


# ----------------------------------------------------------------------------- selftest

def selftest():
    ok = True
    lx = 40.0
    # (1) two obstacles 0.9 apart (gap 0.5 < 1) and a far one: clusters of 2 and 1; extent across the periodic seam
    obs = np.array([[0.2, 5.0], [39.9, 5.0], [20.0, 5.0]])
    e, g = gaps(obs, np.full(3, 0.2), lx, S_MAX)
    lab = clusters(3, e, g, 1.0)
    ok &= lab[0] == lab[1] != lab[2]
    ok &= abs(extent(obs[lab == lab[0], 0], lx) - 0.3) < 1e-9
    # (2) a ring of 8 obstacles whose neighbours are 0.8 apart closes one cell at s = 1; with a grain inside the cell it survives
    ang = np.linspace(0, 2 * np.pi, 9)[:-1]
    rr = 0.8 / (2 * np.sin(np.pi / 8))
    ring = np.column_stack([20 + rr * np.cos(ang), 10 + rr * np.sin(ang)])
    e, g = gaps(ring, np.full(8, 0.2), lx, S_MAX)
    ok &= betti1_alive(8, e, g, 1.0) == 1
    ok &= betti1_alive(8, e, g, 0.3) == 0       # gaps 0.4: not yet a loop at 0.3
    # (3) a V trap: a grain resting on two obstacles is primary; it joins them and closes the cell above a third pair
    r_o = 0.2
    o = np.array([[10.0, 10.0], [11.2, 10.0], [30.0, 30.0]])
    grain = np.array([[10.6, 10.0 + math.sqrt((r_o + 0.5) ** 2 - 0.6 ** 2)]])
    dsc = describe(o, r_o, grain, lx)
    ok &= dsc['n_prim'] == 1 and dsc['wall'] == 2.0
    # a grain resting on another grain is not primary
    dsc2 = describe(o, r_o, np.vstack([grain, grain + [0.0, 1.0]]), lx)
    ok &= dsc2['n_prim'] == 1 and abs(dsc2['share_prim'] - 0.5) < 1e-12
    # (4) a ring of 12 obstacles (gaps 0.5) with one removed is open at s = 1 (gap 1.34 at the hole); a grain in the hole closes it
    a12 = np.linspace(0, 2 * np.pi, 13)[:-1]
    rr = 0.9 / (2 * np.sin(np.pi / 12))
    ring = np.column_stack([20 + rr * np.cos(a12), 10 + rr * np.sin(a12)])[1:]
    e, g = gaps(ring, np.full(11, 0.2), lx, S_MAX)
    open_cell = betti1_alive(11, e, g, 1.0)
    pts = np.vstack([ring, (ring[0] + ring[-1]) / 2])
    e, g = gaps(pts, np.array([0.2] * 11 + [0.5]), lx, S_MAX)
    ok &= open_cell == 0 and betti1_alive(12, e, g, 1.0) == 1
    print('selftest', 'passed' if ok else 'FAILED')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
