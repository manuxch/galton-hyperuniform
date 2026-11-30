#!/usr/bin/env python3
"""Collision diagnostics of the single-particle test against Bruno et al. (2003), from runs of
scripts/g1_bruno2003.sh made with COLLISIONS=1 (OUT/<geometry>/<contacts>/collisions.dat).

    scripts/g1_collisions.py OUT [--data FILE]

For every run it splits the contact episodes of each grain into encounters (an obstacle other
than the one of the grain's previous episode) and repeats (the same obstacle again: a rebound or a
contact that breaks and remakes), and measures:
  xi/L      band height over the mean number of episodes per grain (as in the table of g1_bruno2003_table.py), and over
            the mean number of encounters (xi_enc)
  e_eff     median of -v_n_out / v_n_in over encounters (normal from the obstacle centre)
  t_eff     median of v_t_out / v_t_in over oblique encounters (|v_t| > |v_n| / 2), centre velocity
  dvx2      <(vx_out - vx_in)^2> / <v_in^2> over encounters: lateral kick per collision, against the
            same quantity for the collision rule of their model (e_n = 0.35, e_t = 0.7, no rotation)
            applied to the same incoming states (dvx2_B)
  rows      fraction of steps between successive encounters that go down 1 row, 2 or more, stay in
            the same row or go up
  lx0/L     uncorrelated random walk from the encounters: <dx^2> per encounter times encounters per
            unit depth; rho1 is the lag-1 correlation of successive lateral steps, and lxK/L adds the
            correlations up to lag 5: lx0 (1 + 2 sum rho_k). lx/L is the measured dispersivity
            (stats.txt, lower half of the board).
Only episodes with a normal impulse count (an episode without one is a speculative near miss).
With --data, writes the per-run table to FILE (and the exit-angle histograms next to it).
"""
import argparse
import math
from pathlib import Path

import numpy as np

COLS = ['grain', 'obstacle', 'step_begin', 'step_end', 'x', 'y', 'rx', 'ry', 'vx_in', 'vy_in', 'w_in',
        'vx_out', 'vy_out', 'w_out', 'impulse', 'sep_min', 'complete']
BRUNO_EN, BRUNO_ET = 0.35, 0.7
LAGS = 5
ANGLE_BINS = np.linspace(-180.0, 180.0, 73)


def header(path):
    head = {}
    for line in path.read_text().splitlines():
        if not line.startswith('#'):
            break
        k, _, v = line[1:].partition(':')
        head[k.strip()] = v.strip()
    return head


def load(path):
    head = header(path)
    assert head['columns'].split() == COLS, f'{path}: unexpected columns'
    c = np.loadtxt(path, comments='#', ndmin=2)
    return {k: c[:, i] for i, k in enumerate(COLS)}


def stat(path, key):
    for line in path.read_text().splitlines():
        t = line.split()
        if len(t) >= 5 and t[0] == key and t[1] == '-':
            return float(t[2])
    return float('nan')


def analyse(run):
    geo = run.parent
    lat = header(geo / 'lattice.obs')
    a, R, Ly = float(lat['d_min']), float(lat['R']), float(lat['Ly'])
    pts = np.loadtxt(geo / 'lattice.obs', comments='#', ndmin=2)
    dy = a * math.sqrt(3) / 2
    row_of = np.rint(pts[:, 1] / dy).astype(int)
    c = load(run / 'collisions.dat')
    traj = np.loadtxt(run / 'trajectories.dat', comments='#', ndmin=2)
    n_grains = traj.shape[0]
    hits = traj[:, 5].sum()
    real = c['impulse'] > 0
    c = {k: v[real] for k, v in c.items()}
    order = np.lexsort((c['step_begin'], c['grain']))
    c = {k: v[order] for k, v in c.items()}
    g, ob = c['grain'].astype(int), c['obstacle'].astype(int)
    first = np.ones(len(g), bool)
    first[1:] = g[1:] != g[:-1]
    enc = first.copy()
    enc[1:] |= ob[1:] != ob[:-1]

    # Per-collision law over encounters.
    r = np.hypot(c['rx'], c['ry'])
    nx, ny = c['rx'] / r, c['ry'] / r
    vin = np.stack([c['vx_in'], c['vy_in']])
    vout = np.stack([c['vx_out'], c['vy_out']])
    vn_in = vin[0] * nx + vin[1] * ny
    vn_out = vout[0] * nx + vout[1] * ny
    vt_in = -vin[0] * ny + vin[1] * nx
    vt_out = -vout[0] * ny + vout[1] * nx
    short = (c['step_end'] - c['step_begin']) <= 20
    sel = enc & short & (vn_in < -0.05)
    e_eff = np.median(-vn_out[sel] / vn_in[sel])
    obl = sel & (np.abs(vt_in) > 0.5 * np.abs(vn_in))
    t_eff = np.median(vt_out[obl] / vt_in[obl])
    # Their rule on the same incoming states: v' = -e_n v_n n + e_t v_t t.
    vx_B = -BRUNO_EN * vn_in * nx + BRUNO_ET * vt_in * (-ny)
    vy_B = -BRUNO_EN * vn_in * ny + BRUNO_ET * vt_in * nx
    v2 = np.mean(c['vx_in'][sel] ** 2 + c['vy_in'][sel] ** 2)
    dvx2 = np.mean((c['vx_out'][sel] - c['vx_in'][sel]) ** 2) / v2
    dvx2_B = np.mean((vx_B[sel] - c['vx_in'][sel]) ** 2) / v2
    ang = np.degrees(np.arctan2(c['vx_out'][sel], -c['vy_out'][sel]))
    ang_B = np.degrees(np.arctan2(vx_B[sel], -vy_B[sel]))
    up = np.mean(c['vy_out'][sel] > 0)
    up_B = np.mean(vy_B[sel] > 0)

    # Lateral steps between successive encounters of the same grain.
    ge, xe, re_ = g[enc], c['x'][enc], row_of[ob[enc]]
    same = ge[1:] == ge[:-1]
    dx = (xe[1:] - xe[:-1])[same]
    drow = (re_[:-1] - re_[1:])[same]
    frac = [np.mean(drow == 1), np.mean(drow >= 2), np.mean(drow == 0), np.mean(drow < 0)]
    n_enc = enc.sum() / n_grains
    lx0 = np.mean(dx ** 2) * n_enc / Ly
    gs = ge[1:][same]  # grain of each step; the steps of a grain are contiguous and in time order
    rho = []
    for k in range(1, LAGS + 1):
        m = gs[k:] == gs[:-k]
        rho.append(np.mean((dx[:-k] * dx[k:])[m]) / np.mean(dx ** 2))
    lxK = lx0 * (1 + 2 * sum(rho))
    return dict(geometry=geo.name, contacts=run.name, a=a, R=R, deff=1 / (a - 2 * R),
                xi=Ly / (hits / n_grains) / a, xi_enc=Ly / n_enc / a, repeat=1 - enc.sum() / len(enc),
                e_eff=e_eff, t_eff=t_eff, dvx2=dvx2, dvx2_B=dvx2_B, up=up, up_B=up_B,
                down1=frac[0], down2=frac[1], same_row=frac[2], up_row=frac[3],
                lx0=lx0 / a, rho1=rho[0], lxK=lxK / a, lx=stat(run / 'stats.txt', 'l_x') / a,
                hist=np.histogram(ang, ANGLE_BINS, density=True)[0],
                hist_B=np.histogram(ang_B, ANGLE_BINS, density=True)[0])


FIELDS = [('geometry', '{:<10}'), ('contacts', '{:<12}'), ('deff', '{:6.3f}'), ('xi', '{:6.2f}'),
          ('xi_enc', '{:6.2f}'), ('repeat', '{:6.3f}'), ('e_eff', '{:6.3f}'), ('t_eff', '{:6.3f}'),
          ('dvx2', '{:6.3f}'), ('dvx2_B', '{:6.3f}'), ('up', '{:6.3f}'), ('up_B', '{:6.3f}'),
          ('down1', '{:6.3f}'), ('down2', '{:6.3f}'), ('same_row', '{:6.3f}'), ('up_row', '{:6.3f}'),
          ('lx0', '{:6.2f}'), ('rho1', '{:6.3f}'), ('lxK', '{:6.2f}'), ('lx', '{:6.2f}')]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('out', type=Path)
    ap.add_argument('--data', type=Path)
    args = ap.parse_args()
    rows = [analyse(p.parent) for p in sorted(args.out.glob('*/*/collisions.dat'))]
    rows.sort(key=lambda r: (r['contacts'], r['deff']))
    names = ' '.join(f'{k:>6}' if i > 1 else (f'{k:<10}' if i == 0 else f'{k:<12}') for i, (k, _) in enumerate(FIELDS))
    lines = ['# columns: ' + ' '.join(k for k, _ in FIELDS)]
    print('# ' + names)
    for r in rows:
        line = ' '.join(f.format(r[k]) for k, f in FIELDS)
        print('  ' + line)
        lines.append(line)
    if args.data:
        doc = [f'# Collision diagnostics of the single-particle runs (scripts/g1_collisions.py {args.out}).',
               f'# Their collision rule: e_n = {BRUNO_EN}, e_t = {BRUNO_ET}, no rotation.']
        args.data.write_text('\n'.join(doc + lines) + '\n')
        centres = 0.5 * (ANGLE_BINS[1:] + ANGLE_BINS[:-1])
        hist = ['# Exit angle of encounters, degrees from the downward vertical (positive: +x), '
                'probability density per degree.',
                '# columns: angle ' + ' '.join(f"{r['geometry']}:{r['contacts']}:{w}" for r in rows for w in ('box2d', 'bruno'))]
        for i, x in enumerate(centres):
            hist.append(f'{x:7.1f} ' + ' '.join(f"{r[w][i]:.5f}" for r in rows for w in ('hist', 'hist_B')))
        args.data.with_name(args.data.stem + '_angles.dat').write_text('\n'.join(hist) + '\n')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
