"""Readers of the structural data of the obstacle arrangements for ks_gr.py and ks_nn.py (descriptive).

Sets (stealthy chi = 0.3 against the matched fluid; one row per pattern):
  fc       stage fluid_control: 8 stealthy + 12 fluid at rho_O = 0.2, box 320 x 76.56 (torus). The 8 stealthy
           patterns are the reference the fluid potential was fitted to.
  t1_0.2   runs/arrays/t1/rho0.2: 30 + 30, production box (Lx = 319.6), array_stats outputs in .../stats
  t1_0.1   runs/arrays/t1/rho0.1: 30 + 30
All lengths in grain diameters; a = rho_O^(-1/2) is the mean spacing. g(r) is the one of array_stats (torus, bins of a/50,
up to 5a), read from the .stats files.
"""
import hashlib
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree


def read_stats(path):
    """Header (dict) and blocks (dict of arrays) of an array_stats output."""
    head, blocks, cur = {}, {}, None
    for line in open(path):
        if line.startswith('# block:'):
            cur = line.split(':', 1)[1].strip()
            blocks[cur] = []
        elif line.startswith('#'):
            if cur is None and ':' in line:
                k, v = line[2:].split(':', 1)
                head[k.strip()] = v.strip()
        elif line.strip() and cur:
            blocks[cur].append([float(x) for x in line.split()])
    return head, {k: np.array(v) for k, v in blocks.items()}


def read_obs(path):
    """(header dict, points (n, 2)) of an obstacle file (format v1)."""
    head, pts = {}, []
    for line in open(path):
        if line.startswith('#'):
            if ':' in line:
                k, v = line[2:].split(':', 1)
                head[k.strip()] = v.strip()
        elif line.strip():
            pts.append([float(x) for x in line.split()[:2]])
    return head, np.array(pts)


def nn_distances(pts, Lx, reach=6.0):
    """Distance to the first neighbour of every obstacle: periodic in x, open in y (the geometry the grains see,
    as hg::nearest_distances with the dynamic box). Periodic images within `reach` of the x edges are added."""
    left = pts[pts[:, 0] < reach] + [Lx, 0.0]
    right = pts[pts[:, 0] > Lx - reach] - [Lx, 0.0]
    allp = np.vstack([pts, left, right])
    d, _ = cKDTree(allp).query(pts, k=2)
    return d[:, 1]


def sets(arrays):
    """Dict set name -> (stealthy files, fluid files) of (stats path, obs path), under `arrays` (HG_RUNS/arrays)."""
    arrays = Path(arrays)
    out = {}
    st = sorted((arrays / 'fluid_control/stealthy').glob('*.stats'))
    fl = sorted((arrays / 'fluid_control/fluid').glob('*.stats'))
    out['fc'] = ([(s, s.with_suffix('.obs')) for s in st], [(s, s.with_suffix('.obs')) for s in fl])
    for rho in ('0.2', '0.1'):
        b = arrays / f't1/rho{rho}'
        stl = sorted((b / 'stats').glob('stealthy-chi0.3_*.stats'))
        fll = sorted((b / 'stats').glob('fluid_*.stats'))
        out[f't1_{rho}'] = ([(s, b / 'stealthy-chi0.3' / (s.stem + '.obs')) for s in stl],
                            [(s, b / 'fluid' / (s.stem + '.obs')) for s in fll])
    return out


def sha256_file(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()
