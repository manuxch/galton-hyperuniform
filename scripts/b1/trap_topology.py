#!/usr/bin/env python3
"""H0 persistence of the V traps of the B1 arrangements.

    trap_topology.py [--t1 runs/arrays/t1/rho0.2] [--array-stats bin/array_stats] [--output data/b1/trap_h0.txt]

For every arrangement arr000-arr011 of stealthy, fluid and perturbed (T1, rho_O = 0.2, reference units: grain d = 1) and every grain
size of B1 (1, 1.2, 1.4, 1.5; the triangular lattice at 1.6, 1.8, 1.9), array_stats --trap-sites gives the rest points of a grain in
the V traps. Their H0 persistence (Vietoris-Rips, radius = half the edge, periodic in x) is the set of edges of their minimum spanning
tree: a bar dies at half the length of the edge that merges it. Written per (class, size): the number of traps per unit area, the
quantiles of the H0 death radii in grain diameters, and the share of traps whose nearest trap is closer than one grain diameter
(two grains resting there touch: if both traps fill, they form a pile), and closer than 1.5 d.
"""
import argparse
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import minimum_spanning_tree
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
from hgpaths import BIN, DATA, RUNS  # noqa: E402
ISO = {'stealthy': 'stealthy-chi0.3', 'fluid': 'fluid', 'perturbed': 'perturbed-matchv'}
SIZES = [1.0, 1.2, 1.4, 1.5]
SIZES_TRI = [1.6, 1.8, 1.9]


def sites(binary, path, sizes):
    r = subprocess.run([binary, '--grain', ','.join(f'{d:g}' for d in sizes), '--trap-sites', '--voids', '1000', '--radii', '2',
                        '--windows', '10', str(path)], capture_output=True, text=True, check=True)
    lx = area = None
    out, block = {d: [] for d in sizes}, None
    for line in r.stdout.splitlines():
        if line.startswith('# block:'):
            block = line.split()[2]
            continue
        if line.startswith('#') or not line.strip():
            continue
        if block == 'trap_sites':
            g, _, _, x, y = line.split()
            out[float(g)].append((float(x), float(y)))
    for line in open(path):
        if line.startswith('# Lx:'):
            lx = float(line.split()[2])
        elif line.startswith('# Ly:'):
            area = float(line.split()[2])
    return {d: np.array(v) for d, v in out.items()}, lx, lx * area


def h0(pts, lx):
    """Death radii of the H0 bars (half the MST edges, minimum image in x) and nearest-neighbour distances."""
    tree = cKDTree(np.column_stack([pts[:, 0] % lx, pts[:, 1]]), boxsize=[lx, 1e9])
    nn = tree.query(tree.data, k=2)[0][:, 1]
    k = min(12, len(pts) - 1)
    d, j = tree.query(tree.data, k=k + 1)
    rows = np.repeat(np.arange(len(pts)), k)
    from scipy.sparse import coo_matrix
    g = coo_matrix((d[:, 1:].ravel(), (rows, j[:, 1:].ravel())), shape=(len(pts), len(pts))).tocsr()
    mst = minimum_spanning_tree(g)
    return 0.5 * mst.data, nn


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--t1', default=str(RUNS / 'arrays/t1/rho0.2'))
    ap.add_argument('--array-stats', default=str(BIN / 'array_stats'))
    ap.add_argument('--output', default=str(DATA / 'b1/trap_h0.txt'))
    a = ap.parse_args()
    t1 = Path(a.t1)
    files = {k: sorted((t1 / fam).glob('*_arr0[01]?.obs'))[:12] for k, fam in ISO.items()}
    files['tri'] = [next((t1 / 'lattice').glob('*.obs'))]
    lines = ['# B1: H0 persistence of the V traps (rest points of a grain), reference units (grain d = 1), per class and grain size',
             '# per arrangement, then mean over the arrangements of the class: n_traps, traps per unit area, quantiles 10/50/90 % of',
             '# the H0 death radius, share of traps with another within 1 d (pile-prone) and within 1.5 d',
             '# columns: class d n_arrangements traps_per_area death_q10 death_q50 death_q90 share_nn_lt_1d share_nn_lt_1.5d sd_share_1d']
    for cls, fs in files.items():
        sizes = SIZES_TRI if cls == 'tri' else SIZES
        per = {d: [] for d in sizes}
        for f in fs:
            s, lx, area = sites(a.array_stats, f, sizes)
            for d in sizes:
                pts = s[d]
                deaths, nn = h0(pts, lx) if len(pts) > 2 else (np.array([np.nan]), np.array([np.nan]))
                per[d].append((len(pts) / area, *np.quantile(deaths, [0.1, 0.5, 0.9]), np.mean(nn < d), np.mean(nn < 1.5 * d)))
        for d in sizes:
            v = np.array(per[d])
            m = v.mean(axis=0)
            sd = v[:, 4].std(ddof=1) if len(v) > 1 else 0.0
            lines.append(f'{cls} {d:g} {len(v)} {m[0]:.5f} {m[1]:.3f} {m[2]:.3f} {m[3]:.3f} {m[4]:.3f} {m[5]:.3f} {sd:.3f}')
    Path(a.output).write_text('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    sys.exit(main())
