#!/usr/bin/env python3
"""Rest sites of an obstacle arrangement, their shape, and where the trapped grains of its runs stopped.

    trap_shapes.py --runs RUNS_DIR --arrays ARRAYS_DIR --out OUT_DIR [--traj-convert TRAJ_CONVERT] [-j N]

RUNS_DIR is the runs/ directory of a launch.py sweep (one subdirectory per run, with params.in and
trajectories.dat); ARRAYS_DIR holds the obstacle files, found by their sha256_body. For every
arrangement with runs it writes OUT_DIR/<sha256_body[:16]>.sites, one row per rest site, and
OUT_DIR/summary.dat, one row per arrangement.

Rest site. A grain of diameter d at rest touches at least two obstacles (grains do not interact in
dilute mode), so its centre is the upper point g at distance rho = R + d/2 from two obstacle centres
a, b with |b - a| < 2 rho. Every such point is a site; it is
  V        a V trap as array_stats counts it (src/array_structure.hpp): the grain lies strictly
           between a and b in x (contact normals bracket the vertical, rest without friction) and no
           third obstacle overlaps the grain at g;
  tilted   not between a and b in x (rest needs friction), and not blocked;
  blocked  a third obstacle overlaps the grain at g (the site cannot be reached).
Shape of a site (lengths in d, angles in degrees):
  gap      |b - a| - 2R, the free gap of the pair
  tilt     angle of b - a from the horizontal, in [0, 90]
  margin   min over the two contacts of the angle between the contact normal (g - a)/rho and the
           vertical, signed: positive when the normals bracket the vertical (V sites), negative for
           tilted sites; the tilt the gravity can lean on before the grain rolls off without friction
  clear    free fall height above g: smallest y_k - g_y over obstacles k above g with
           |x_k - g_x| < rho (inf if none), how shielded the site is from the grains above
  y        height of g in the obstacle file (the band runs from y = 0 to Ly; grains enter at Ly)
  upR, downR  obstacles (other than a and b) within R = 2, 4, 8 of g, above and below its height:
           the local environment that steers the grains toward the site

Captures. A trapped grain ends at x = x_inject + dx (mod Lx). Its height is known only to the band
between the deepest sample depth it reached, D_k, and the next one: y in (Ly - D_{k+1}, Ly - D_k]
(D_0 = 0; below the last depth, y > -1). It is assigned to the site of any kind inside that band
(with 1 d of slack) whose x is closest, within --tol; otherwise it is unmatched. Per site: captures
(number of trapped grains), and flux, the fraction of the arrangement's grains not trapped at a site
above it (y_site greater), so that captures / (n flux) is the capture probability of the grains that
reach its height.
"""
import argparse
import math
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hgpaths import BIN  # noqa: E402

ENV_RADII = (2, 4, 8)


def read_obs(path):
    h, pts = {}, []
    for line in open(path):
        if line.startswith('#'):
            if ':' in line:
                k, v = line[1:].split(':', 1)
                h[k.strip()] = v.strip()
            continue
        if line.strip():
            x, y = line.split()[:2]
            pts.append((float(x), float(y)))
    if h.get('boundary') != 'periodic_x':
        sys.exit(f'{path}: only periodic_x arrangements')
    return h, np.array(pts)


def sites(p, Lx, Ly, R, dg):
    """Rest sites: rows (i, j, gx, gy, kind, gap, tilt, margin, clear, up/down counts); kind 0 V, 1 tilted, 2 blocked."""
    rho = R + 0.5 * dg
    tree = cKDTree(np.column_stack([p[:, 0] % Lx, p[:, 1]]), boxsize=[Lx, 10 * Ly + 10])
    out = []
    for i, j in sorted(tree.query_pairs(2 * rho - 1e-12)):
        dx = p[j, 0] - p[i, 0]
        dx -= Lx * round(dx / Lx)
        dy = p[j, 1] - p[i, 1]
        dist = math.hypot(dx, dy)
        if not dist > 0:
            continue
        h = math.sqrt(rho * rho - 0.25 * dist * dist)
        nx, ny = -dy / dist, dx / dist
        if ny < 0:
            nx, ny = -nx, -ny
        if not ny > 0:
            continue
        gx, gy = p[i, 0] + 0.5 * dx + h * nx, p[i, 1] + 0.5 * dy + h * ny
        xa, xb = p[i, 0], p[i, 0] + dx
        between = min(xa, xb) < gx < max(xa, xb)
        gxr = gx % Lx
        blocked = any(k not in (i, j) for k in tree.query_ball_point([gxr, gy], rho * (1 - 1e-9)))
        kind = 2 if blocked else (0 if between else 1)
        # contact normals from each obstacle to the grain, angle to the vertical (signed toward the other)
        ang = []
        for (ox, oy), sgn in (((xa, p[i, 1]), 1 if xb > xa else -1), ((xb, p[i, 1] + dy), -1 if xb > xa else 1)):
            ux, uy = (gx - ox) / rho, (gy - oy) / rho
            ang.append(math.degrees(math.atan2(sgn * ux, uy)))
        margin = min(ang)
        tilt = abs(math.degrees(math.atan2(dy, abs(dx))))
        above = [k for k in tree.query_ball_point([gxr, gy + 0.5 * Ly], 0.5 * Ly + rho)
                 if p[k, 1] > gy and abs(((p[k, 0] - gx + 0.5 * Lx) % Lx) - 0.5 * Lx) < rho and k not in (i, j)]
        clear = min((p[k, 1] - gy for k in above), default=math.inf)
        env = []
        for r in ENV_RADII:
            near = [k for k in tree.query_ball_point([gxr, gy], r) if k not in (i, j)]
            env += [sum(p[k, 1] > gy for k in near), sum(p[k, 1] <= gy for k in near)]
        out.append((i, j, gxr, gy, kind, dist - 2 * R, tilt, margin, clear, *env))
    return out


def read_text_traj(path):
    """Columns of a text trajectory file written by traj_convert (the strict reader checked it)."""
    cols, rows = None, []
    for line in open(path):
        if line.startswith('# columns:'):
            cols = line.split(':', 1)[1].split()
        elif line.startswith('#') or not line.strip():
            continue
        else:
            rows.append([float(x) for x in line.split()])
    a = np.array(rows)
    return {c: a[:, k] for k, c in enumerate(cols)}


def one(task):
    sha, obs_path, run_dirs, out_dir, conv, dg, tol = task
    h, p = read_obs(obs_path)
    Lx, Ly, R = float(h['Lx']), float(h['Ly']), float(h['R'])
    S = sites(p, Lx, Ly, R, dg)
    gx = np.array([s[2] for s in S])
    gy = np.array([s[3] for s in S])
    cap = np.zeros(len(S), int)
    n_traj = n_trapped = unmatched = ambiguous = 0
    depths = None
    for rd in run_dirs:
        with tempfile.TemporaryDirectory() as td:
            txt = Path(td) / 't.dat'
            subprocess.run([conv, '--to', 'text', str(Path(rd) / 'trajectories.dat'), str(txt)], check=True,
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            c = read_text_traj(txt)
        if depths is None:
            depths = sorted(float(k[6:]) for k in c if k.startswith('dx_at_'))
        n_traj += len(c['id'])
        tr = c['trapped'] > 0.5
        n_trapped += int(tr.sum())
        reached = np.column_stack([np.isfinite(c[f'dx_at_{d:g}']) for d in depths])
        for r in np.nonzero(tr)[0]:
            k = int(reached[r].sum())  # deepest reached = depths[k-1]
            ytop = Ly - (depths[k - 1] if k > 0 else 0.0)
            ybot = Ly - depths[k] if k < len(depths) else -1.0
            x = (c['x_inject'][r] + c['dx'][r]) % Lx
            band = np.nonzero((gy <= ytop + 1.0) & (gy > ybot - 1.0))[0]
            if not len(band):
                unmatched += 1
                continue
            ddx = np.abs((gx[band] - x + 0.5 * Lx) % Lx - 0.5 * Lx)
            order = np.argsort(ddx)
            if ddx[order[0]] > tol:
                unmatched += 1
                continue
            if len(order) > 1 and ddx[order[1]] <= tol:
                ambiguous += 1
            cap[band[order[0]]] += 1
    # flux: grains not trapped at a site above
    order = np.argsort(-gy)
    above = np.cumsum(cap[order]) - cap[order]
    flux = np.empty(len(S))
    flux[order] = 1 - above / max(n_traj, 1)
    name = Path(out_dir) / f'{sha[:16]}.sites'
    with open(name, 'w') as f:
        f.write(f'# trap_shapes.py: {obs_path}\n# sha256_body: {sha}\n# class: {h.get("class")}\n# Lx: {Lx}\n'
                f'# Ly: {Ly}\n# R: {R}\n# grain: {dg}\n# trajectories: {n_traj}\n# trapped: {n_trapped}\n'
                f'# unmatched: {unmatched}\n# ambiguous: {ambiguous}\n'
                '# columns: i j x y kind gap tilt margin clear ' + ' '.join(f'up{r} down{r}' for r in ENV_RADII)
                + ' captures flux\n')
        for s, cp, fl in zip(S, cap, flux):
            f.write(f'{s[0]} {s[1]} {s[2]:.5f} {s[3]:.5f} {s[4]} {s[5]:.5f} {s[6]:.3f} {s[7]:.3f} {s[8]:.4f} '
                    + ' '.join(str(v) for v in s[9:]) + f' {cp} {fl:.5f}\n')
    kinds = np.array([s[4] for s in S])
    cap_k = [int(cap[kinds == k].sum()) for k in range(3)]
    return (f'{sha} {h.get("class")} {Lx:g} {len(p)} {(kinds == 0).sum()} {(kinds == 1).sum()} {(kinds == 2).sum()} '
            f'{n_traj} {n_trapped} {cap_k[0]} {cap_k[1]} {cap_k[2]} {unmatched} {ambiguous}')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--runs', required=True)
    ap.add_argument('--arrays', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--traj-convert', default=str(BIN / 'traj_convert'))
    ap.add_argument('--grain', type=float, default=1.0)
    ap.add_argument('--tol', type=float, default=0.02, help='largest |x_grain - x_site| for a match')
    ap.add_argument('-j', type=int, default=os.cpu_count())
    ap.add_argument('--limit', type=int, default=0, help='only the first N arrangements (testing)')
    args = ap.parse_args()

    by_sha = {}
    for f in Path(args.arrays).rglob('*.obs'):
        for line in open(f):
            if line.startswith('# sha256_body:'):
                by_sha.setdefault(line.split(':', 1)[1].strip(), f)
                break
            if not line.startswith('#'):
                break
    runs = {}
    for rd in sorted(Path(args.runs).iterdir()):
        t = rd / 'trajectories.dat'
        if not t.exists():
            continue
        with open(t, 'rb') as f:
            for raw in f:
                line = raw.decode('utf-8', 'replace')
                if line.startswith('# obstacle_sha256_body:'):
                    runs.setdefault(line.split(':', 1)[1].strip(), []).append(rd)
                    break
                if line.startswith('# end_header'):
                    break
    missing = [s for s in runs if s not in by_sha]
    if missing:
        sys.exit(f'{len(missing)} arrangements of the runs have no obstacle file under {args.arrays}')
    Path(args.out).mkdir(parents=True, exist_ok=True)
    tasks = [(s, by_sha[s], runs[s], args.out, args.traj_convert, args.grain, args.tol) for s in sorted(runs)]
    if args.limit:
        tasks = tasks[:args.limit]
    with ProcessPoolExecutor(args.j) as ex:
        rows = list(ex.map(one, tasks, chunksize=1))
    with open(Path(args.out) / 'summary.dat', 'w') as f:
        f.write(f'# trap_shapes.py --runs {args.runs} --arrays {args.arrays} --grain {args.grain} --tol {args.tol}\n'
                '# columns: sha256_body class Lx n_obstacles sites_V sites_tilted sites_blocked trajectories trapped '
                'captured_V captured_tilted captured_blocked unmatched ambiguous\n')
        f.write('\n'.join(rows) + '\n')
    print(f'{len(rows)} arrangements -> {args.out}')


if __name__ == '__main__':
    main()
