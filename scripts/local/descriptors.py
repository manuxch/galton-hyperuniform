#!/usr/bin/env python3
"""Static local descriptors of the arrangements run in dense flow at d' = 1.2 (B1, B1C, T3, T4), one row per arrangement.

    descriptors.py [--output data/local/descriptors.txt] [--jobs N]

Reference units (grain d = 1, R = 0.2); grain of diameter D = 1.2; periodic in x, open in y (as the grains see the arrangement). Per
arrangement:
  traps       V traps per unit area (array_stats).
  sec         secondary traps per trap: a grain trapped at a V trap is a new obstacle of radius D/2; paired with a neighbouring
              obstacle it makes a V trap of its own (same rule as v_traps) where the next grain rests (scripts/t3/secondary_traps.py).
  block       obstacles (other than the two that hold it) whose free gap to a trapped grain is below D: passages a trapped grain closes,
              per trap.
  nn15        share of traps whose nearest trap is closer than 1.5 D.
  narrow      pairs of obstacles with a free gap in [D, 1.5 D) per obstacle: open passages a grain can still go through, barely.
  fano2, fano4  variance over mean of the number of traps in disks of radius 2 a and 4 a (uniformity of the trap positions).
"""
import argparse
import glob
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
from hgpaths import BIN, DATA, RUNS  # noqa: E402
sys.path.insert(0, str(ROOT / 'scripts' / 't3'))
sys.path.insert(0, str(ROOT / 'scripts' / 'b1'))
from secondary_traps import read_points, secondary  # noqa: E402
from trap_topology import sites  # noqa: E402

D, R = 1.2, 0.2
T1 = RUNS / 'arrays/t1/rho0.2'
B1C_IDX = [i for i in range(12, 29) if i != 17]


def arrangements():
    """(set, class, index, path): the arrangements behind the dense runs at d' = 1.2."""
    out = []
    for i in range(12):
        out += [('B1', 'stealthy', i, T1 / 'stealthy-chi0.3' / f'stealthy-chi0.3_rho0.2_arr{i:03d}.obs'),
                ('B1', 'fluid', i, T1 / 'fluid' / f'fluid_rho0.2_arr{i:03d}.obs'),
                ('B1', 'perturbed', i, T1 / 'perturbed-matchv' / f'perturbed-matchv_rho0.2_arr{i:03d}.obs')]
    for i in B1C_IDX:
        out += [('B1C', 'stealthy', i, T1 / 'stealthy-chi0.3' / f'stealthy-chi0.3_rho0.2_arr{i:03d}.obs'),
                ('B1C', 'fluid', i, T1 / 'fluid' / f'fluid_rho0.2_arr{i:03d}.obs')]
    for f in sorted(glob.glob(str(RUNS / 'arrays/t3/sep/*.obs'))):
        out.append(('T3', 'sep', int(Path(f).stem.split('_arr')[1]), Path(f)))
    for lam in ('20', '5', '2.5'):
        for f in sorted(glob.glob(str(RUNS / f'arrays/t4/lr{lam}/*.obs'))):
            out.append(('T4', f'lr{lam}', int(Path(f).stem.split('_arr')[1]), Path(f)))
    return out


def describe(path):
    binary = str(BIN / 'array_stats')
    s, lx, area = sites(binary, path, [D])
    s = s[D]
    p, lx = read_points(path)
    ly = area / lx
    tree = cKDTree(np.column_stack([p[:, 0] % lx, p[:, 1]]), boxsize=[lx, 1e9])
    rg = D / 2
    block = []
    for gx, gy in s:
        n = 0
        for k in tree.query_ball_point([gx % lx, gy], rg + R + D):
            dx = p[k, 0] - gx
            dx -= lx * np.round(dx / lx)
            dist = np.hypot(dx, p[k, 1] - gy)
            if dist > rg + R + 1e-6 and dist - rg - R < D:
                n += 1
        block.append(n)
    sec, _ = secondary(path, binary)
    st = cKDTree(np.column_stack([s[:, 0] % lx, s[:, 1]]), boxsize=[lx, 1e9])
    nn = st.query(st.data, k=2)[0][:, 1]
    pairs = tree.query_pairs(2 * R + 1.5 * D, output_type='ndarray')
    d = p[pairs[:, 1]] - p[pairs[:, 0]]
    d[:, 0] -= lx * np.round(d[:, 0] / lx)
    gap = np.hypot(d[:, 0], d[:, 1]) - 2 * R
    narrow = np.sum((gap >= D) & (gap < 1.5 * D)) / len(p)
    a = np.sqrt(lx * ly / len(p))
    rng = np.random.default_rng(1)
    fano = []
    for r in (2 * a, 4 * a):
        c = np.array([len(st.query_ball_point([rng.uniform(0, lx), rng.uniform(r, ly - r)], r)) for _ in range(4000)])
        fano.append(c.var(ddof=1) / c.mean())
    return dict(traps=len(s) / area, sec=sec, block=np.mean(block), nn15=np.mean(nn < 1.5 * D), narrow=narrow, fano2=fano[0], fano4=fano[1])


KEYS = ('traps', 'sec', 'block', 'nn15', 'narrow', 'fano2', 'fano4')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--output', default=str(DATA / 'local/descriptors.txt'))
    ap.add_argument('--jobs', type=int, default=12)
    a = ap.parse_args()
    arr = arrangements()
    with ProcessPoolExecutor(a.jobs) as ex:
        res = list(ex.map(describe, [x[3] for x in arr]))
    lines = ["# Static local descriptors at d' = 1.2 (reference units), one row per arrangement (scripts/local/descriptors.py)",
             '# columns: set class idx ' + ' '.join(KEYS)]
    for (st, cls, idx, _), r in zip(arr, res):
        lines.append(f'{st} {cls} {idx} ' + ' '.join(f'{r[k]:.5g}' for k in KEYS))
    Path(a.output).parent.mkdir(parents=True, exist_ok=True)
    Path(a.output).write_text('\n'.join(lines) + '\n')
    print(f'{len(arr)} arrangements -> {a.output}')


if __name__ == '__main__':
    main()
