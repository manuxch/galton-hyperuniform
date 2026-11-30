#!/usr/bin/env python3
"""Early lateral spreading of the single-particle test against the experiment of Bruno et al. (2003), Fig. 4 inset
(L = 5.4 cm, d = 1 cm), from the trajectory files of scripts/g1_bruno2003.sh (Box2D or ENGINE=event).

    scripts/g1_transient.py OUT [OUT ...] --data TABLE [--curves CURVES] [--fig4 FILE]

Reads OUT/L5.4_d1.0/<contacts>/trajectories.dat and the points of the inset of Fig. 4 of Bruno et al.
(Eur. Phys. J. E 11, 131 (2003)), which are NOT distributed with this repository: digitise the inset
yourself (for instance from the vector paths of the published PDF) and write them to FILE (default:
data/g1_bruno2003/bruno2003_fig4.dat, or $HG_BRUNO_DATA/bruno2003_fig4.dat; see data/g1_bruno2003/README.md). Format: '#' comment lines, then one point per line,
    kind  t_s  var_cm2  y_cm
with kind `exp` (the experimental points: mean transit time <t> in s, mean square lateral deviation
<(dx)^2> in cm^2, distance fallen y in cm below the release point) or `sim` (the simulated points of
their paper, y_cm = nan). Only the y values of the exp points enter (y = 0.5, 10, 20, ..., 60 cm).
Reduced units with d = 1 cm: lengths in cm, t in tau = sqrt(d/g) = 1/sqrt(981) s. For every run:
  vy*       <v_y> / sqrt(2 g L) from stats.txt (v_y_fit), for reference
  c         <dx^2> = c <t>^2, least squares through the origin over the depths reached before 1 s
            (as in g1_bruno2003_table.py), d^2 / tau^2. Their experimental points give 0.300.
  r_y       mean over their experimental points at y = 10, ..., 60 cm (distance fallen from the
            release point) of <dx^2>(y) / <dx^2>_exp(y), ours interpolated linearly in y. It compares
            the spreading at equal distance fallen, without the drift velocity that c contains.
Each estimate carries its 95 % bootstrap interval over grains (1000 resamples, seed 1).
With --curves, also writes <dx^2> against <t> (s) and y (cm) for every run.
"""
import argparse
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from hgpaths import BRUNO_DATA  # noqa: E402

GEO = 'L5.4_d1.0'
TAU = 1.0 / math.sqrt(981.0)   # s, for d = 1 cm
FIG4 = BRUNO_DATA / 'bruno2003_fig4.dat'


def load_fig4(path=FIG4):
    exp_t, exp_v, exp_y, sim_t, sim_v = [], [], [], [], []
    if not Path(path).exists():
        raise SystemExit(f'{path} not found: the digitised points of Fig. 4 of Bruno et al. are not distributed; see the docstring')
    for line in Path(path).read_text().splitlines():
        if line.startswith('#') or not line.strip():
            continue
        k, t, v, y = line.split()
        if k == 'exp':
            exp_t.append(float(t)); exp_v.append(float(v)); exp_y.append(float(y))
        else:
            sim_t.append(float(t)); sim_v.append(float(v))
    return (np.array(exp_t), np.array(exp_v), np.array(exp_y)), (np.array(sim_t), np.array(sim_v))


def fit_c(t, v):
    return float((v * t * t).sum() / (t ** 4).sum())


def read_run(d):
    """Lateral displacements and times at the sample depths, the depths, and the release height
    above the top of the band (y_inject - band_top), all in d."""
    path = d / 'trajectories.dat'
    cols, rows = None, []
    for line in path.read_text().splitlines():
        if line.startswith('# columns:'):
            cols = line.split(':', 1)[1].split()
        elif line.startswith('#') or not line.strip():
            continue
        else:
            rows.append([float(x) for x in line.split()])
    a = np.array(rows)
    ix = {c: i for i, c in enumerate(cols)}
    dx = np.array([a[:, ix[c]] for c in cols if c.startswith('dx_at_')]).T
    t = np.array([a[:, ix[c]] for c in cols if c.startswith('t_at_')]).T
    depths = np.array([float(c[len('dx_at_'):]) for c in cols if c.startswith('dx_at_')])
    params = dict(l.split(':', 1) for l in (d / 'params.in').read_text().splitlines()
                  if ':' in l and not l.lstrip().startswith('#'))
    lat = {}
    for line in (d.parent / 'lattice.obs').read_text().splitlines():
        if line.startswith('#') and ':' in line:
            k, _, v = line[1:].partition(':')
            lat[k.strip()] = v.strip()
    a_spacing = float(lat['d_min'])
    drop = float(params['entry_zone']) * a_spacing - 0.5
    vy = None
    for line in (d / 'stats.txt').read_text().splitlines():
        p = line.split()
        if p and p[0] == 'v_y_fit':
            vy = float(p[2]) / math.sqrt(2.0 * a_spacing)
    return dx, t, depths, drop, vy


def estimates(dx, t, depths, drop, exp):
    te, ve, ye = exp
    tm, v = t.mean(0), dx.var(0)
    m = tm < 1.0 / TAU
    c = fit_c(tm[m], v[m])
    k = ye >= 10.0
    r = float((np.interp(ye[k], depths + drop, v) / ve[k]).mean())
    return c, r


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('out', nargs='+', type=Path)
    ap.add_argument('--data', type=Path, required=True)
    ap.add_argument('--curves', type=Path)
    ap.add_argument('--fig4', type=Path, default=FIG4, help='digitised points of Fig. 4 (see above)')
    args = ap.parse_args()
    exp, sim = load_fig4(args.fig4)
    rng = np.random.default_rng(1)
    lines = ['# Transient against Bruno et al. (2003), Fig. 4 inset (L = 5.4 cm, d = 1 cm); scripts/g1_transient.py',
             f'# their points: c_exp {fit_c(exp[0], exp[1]) * TAU ** 2:.3f}, c_sim {fit_c(*sim) * TAU ** 2:.3f} (d^2/tau^2; caption 293.4 cm^2/s^2 = 0.299)',
             '# contacts          vy*      c   c_lo   c_hi  c/c_exp    r_y  r_lo  r_hi']
    curves = ['# <dx^2> (cm^2) against <t> (s) and distance fallen y (cm), L = 5.4 cm, d = 1 cm',
              '# columns: contacts t_s y_cm var_cm2']
    c_exp = fit_c(exp[0], exp[1]) * TAU ** 2
    for out in args.out:
        for d in sorted((out / GEO).iterdir()):
            if not (d / 'trajectories.dat').exists():
                continue
            dx, t, depths, drop, vy = read_run(d)
            c, r = estimates(dx, t, depths, drop, exp)
            boot = np.array([estimates(dx[i], t[i], depths, drop, exp)
                             for i in (rng.integers(0, len(dx), len(dx)) for _ in range(1000))])
            clo, chi = np.percentile(boot[:, 0], [2.5, 97.5])
            rlo, rhi = np.percentile(boot[:, 1], [2.5, 97.5])
            lines.append(f'  {d.name:<16} {vy:6.3f} {c:6.3f} {clo:6.3f} {chi:6.3f}  {c / c_exp:7.2f} '
                         f'{r:6.2f} {rlo:5.2f} {rhi:5.2f}')
            for tt, yy, vv in zip(t.mean(0) * TAU, depths + drop, dx.var(0)):
                if tt < 1.3:
                    curves.append(f'{d.name} {tt:.4f} {yy:.3f} {vv:.3f}')
    args.data.write_text('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    if args.curves:
        args.curves.write_text('\n'.join(curves) + '\n')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
