#!/usr/bin/env python3
"""Secondary V traps of the T3 arrangements (exploratory, after the preregistered tests).

    secondary_traps.py [--b1c runs/b1c_results/b1c/runs] [--t3 runs/t3_results/t3/runs] [--output data/t3/secondary.txt]

A grain trapped in a V trap is a new obstacle (radius d'/2 instead of R). Paired with a neighbouring obstacle it can make a new V trap
(same rule as array_structure.hpp, v_traps): their free gap is below d', the rest point of a grain on both lies strictly between them
in x, and no other obstacle overlaps it there. For grains of d' = 1.2 (reference units) this counts, per arrangement, the secondary traps
per primary trap and the share of primary traps that have at least one (stealthy and fluid of B1C, trap-separated fluid of T3). Then it
correlates the count, per arrangement, with the pile share and T_inf of the runs, pooled and within each class.
"""
import argparse
import glob
import sys
from pathlib import Path

import numpy as np
from scipy import stats
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
from hgpaths import BIN, DATA, RUNS  # noqa: E402
sys.path.insert(0, str(ROOT / 'scripts' / 'b1'))
import flow  # noqa: E402
from trap_topology import sites  # noqa: E402

D, R = 1.2, 0.2
T1 = RUNS / 'arrays/t1/rho0.2'
INDICES = [i for i in range(12, 29) if i != 17]


def read_points(path):
    lx, pts = None, []
    for line in open(path):
        if line.startswith('# Lx:'):
            lx = float(line.split()[2])
        elif not line.startswith('#') and line.strip():
            pts.append([float(v) for v in line.split()])
    return np.array(pts), lx


def secondary(path, binary):
    s, _, _ = sites(binary, path, [D])
    s = s[D]
    p, lx = read_points(path)
    tree = cKDTree(np.column_stack([p[:, 0] % lx, p[:, 1]]), boxsize=[lx, 1e9])
    rg = D / 2
    a, b = 2 * rg, R + rg   # rest point: 2 rg from the trapped grain, R + rg from the obstacle
    counts = []
    for gx, gy in s:
        gx %= lx
        n = 0
        for k in tree.query_ball_point([gx, gy], rg + R + D):
            dx = p[k, 0] - gx
            dx -= lx * np.round(dx / lx)
            dy = p[k, 1] - gy
            dist = np.hypot(dx, dy)
            if dist - rg - R >= D or dist > a + b:
                continue
            xpar = (a * a - b * b + dist * dist) / (2 * dist)
            h2 = a * a - xpar * xpar
            if h2 <= 0:
                continue
            ux, uy = dx / dist, dy / dist
            nx, ny = -uy, ux
            if ny < 0:
                nx, ny = -nx, -ny
            if ny <= 0:
                continue
            px, py = xpar * ux + np.sqrt(h2) * nx, xpar * uy + np.sqrt(h2) * ny
            if not min(0.0, dx) < px < max(0.0, dx):
                continue
            if any(j != k for j in tree.query_ball_point([(gx + px) % lx, gy + py], b * (1 - 1e-12))):
                continue
            n += 1
        counts.append(n)
    c = np.array(counts)
    return c.mean(), np.mean(c > 0)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--b1c', default=str(RUNS / 'b1c_results/b1c/runs'))
    ap.add_argument('--t3', default=str(RUNS / 't3_results/t3/runs'))
    ap.add_argument('--array-stats', default=str(BIN / 'array_stats'))
    ap.add_argument('--output', default=str(DATA / 't3/secondary.txt'))
    a = ap.parse_args()
    files = {'stealthy': [T1 / 'stealthy-chi0.3' / f'stealthy-chi0.3_rho0.2_arr{i:03d}.obs' for i in INDICES],
             'fluid': [T1 / 'fluid' / f'fluid_rho0.2_arr{i:03d}.obs' for i in INDICES],
             'sep': [Path(f) for f in sorted(glob.glob(str(RUNS / 'arrays/t3/sep/*.obs')))]}
    sec = {}
    lines = [f'# T3, exploratory: secondary V traps (a trapped grain of d\' = {D:g} as an obstacle), per primary trap',
             '# columns: class n_arrangements per_trap sd share_with_one sd']
    for cls, fs in files.items():
        v = []
        for f in fs:
            m, share = secondary(f, a.array_stats)
            sec[(cls, int(f.stem.split('_arr')[1][:3]))] = m
            v.append((m, share))
        v = np.array(v)
        lines.append(f'{cls} {len(v)} {v[:, 0].mean():.3f} {v[:, 0].std(ddof=1):.3f} {v[:, 1].mean():.3f} {v[:, 1].std(ddof=1):.3f}')
    runs = [r for r in flow.load([a.b1c, a.t3], True) if r['d'] == D]
    lines.append('# Pearson r over the arrangements of the secondary traps per trap with the observable: pooled, per class, fluid + sep')
    for rate, key in ((0.01, 'pile'), (0.03, 'pile'), (0.03, 'T_inf'), (0.1, 'T_inf')):
        rs = [r for r in runs if r['rate'] == rate and (r['cls'], r['idx']) in sec]
        x = np.array([sec[(r['cls'], r['idx'])] for r in rs])
        y = np.array([r[key] for r in rs])
        c = np.array([r['cls'] for r in rs])
        cells = [f'all {stats.pearsonr(x, y)[0]:+.2f}'] + [f'{k} {stats.pearsonr(x[c == k], y[c == k])[0]:+.2f}' for k in files]
        m = c != 'stealthy'
        r_fs, p_fs = stats.pearsonr(x[m], y[m])
        lines.append(f'{key} Phi={rate:g}: ' + '  '.join(cells) + f'  fluid+sep {r_fs:+.2f} (p {p_fs:.3f})')
    text = '\n'.join(lines) + '\n'
    Path(a.output).write_text(text)
    print(text, end='')


if __name__ == '__main__':
    main()
