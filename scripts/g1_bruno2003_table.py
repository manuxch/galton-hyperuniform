#!/usr/bin/env python3
"""Comparison table of the single-particle test against Bruno et al. (2003), from the output of
scripts/g1_bruno2003.sh (OUT/<geometry>/<contacts>/stats.txt and params.in).

    scripts/g1_bruno2003_table.py OUT

Reduced units (d = g = 1); a = L/d, R = rc/d, d_eff = 1/(a - 2R). Columns:
  vy*      <v_y> / sqrt(2 g L), drift velocity from the slope of y against <t> (v_y_fit)
  curve    1/(0.500 + 2.397 sqrt(d_eff)), a fit to the curve drawn in their Fig. 3 through their data
           (the formula (0.6 + d_eff)^(-1/2) of their text does not describe the plotted curve)
  lx/L     transverse dispersivity, slope of <dx^2> against y, over the lower half of the board
  model    y_1/2 / L = 0.6931 (sqrt(3)/2) a / (1 + 2R), their mean-free-path model (eq. 3); in their
           Fig. 5 it follows the distance between collisions xi, and their l_x is 0.6-0.8 times it
  c        <dx^2> = c <t>^2 over the depths reached before 1 s (t = sqrt(981 / d[cm]) tau), d^2 / tau^2;
           their experiment gives 293.4 cm^2/s^2 for d = 1 cm, L = 5.4 cm, i.e. 0.299
  trapped  fraction of grains that did not leave
Each estimate carries the half-width of its 95 % bootstrap interval.
"""
import math
import sys
from pathlib import Path


def read_stats(path):
    obs = {}
    for line in path.read_text().splitlines():
        if line.startswith('#') or not line.strip():
            continue
        t = line.split()
        obs[(t[0], t[1])] = tuple(float(x) for x in t[2:5])
    return obs


def read_params(path):
    p = {}
    for line in path.read_text().splitlines():
        line = line.split('#', 1)[0].strip()
        if ':' in line:
            k, v = line.split(':', 1)
            p[k.strip()] = v.strip()
    return p


def lattice(path):
    head = {}
    for line in path.read_text().splitlines():
        if not line.startswith('#'):
            break
        k, _, v = line[1:].partition(':')
        head[k.strip()] = v.strip()
    return float(head['d_min']), float(head['R'])


def transient(obs, depths, t_max):
    """Least-squares c in var = c t^2 (through the origin) over depths with t_mean < t_max."""
    num = den = 0.0
    n = 0
    for y in depths:
        t = obs.get(('t_mean', y))
        v = obs.get(('var_dx', y))
        if not t or not v or not (t[0] < t_max):
            continue
        num += v[0] * t[0] ** 2
        den += t[0] ** 4
        n += 1
    return num / den if n >= 2 else float('nan')


def main():
    if len(sys.argv) == 2 and sys.argv[1] in ('-h', '--help'):
        print(__doc__)
        return 0
    if len(sys.argv) != 2:
        print(__doc__)
        return 2
    out = Path(sys.argv[1])
    rows = []
    for stats in sorted(out.glob('*/*/stats.txt')):
        geo, contacts = stats.parent.parent.name, stats.parent.name
        a, R = lattice(stats.parent.parent / 'lattice.obs')
        deff = 1.0 / (a - 2 * R)
        obs = read_stats(stats)
        depths = read_params(stats.parent / 'params.in')['sample_depths'].split()
        depths = [d.rstrip('0').rstrip('.') if '.' in d else d for d in depths]
        s = math.sqrt(2 * a)
        vy = obs[('v_y_fit', '-')]
        lx = obs[('l_x', '-')]
        rows.append((contacts, deff, geo, a, R,
                     vy[0] / s, (vy[2] - vy[1]) / 2 / s, 1.0 / (0.500 + 2.397 * math.sqrt(deff)),
                     lx[0] / a, (lx[2] - lx[1]) / 2 / a, 0.6931 * math.sqrt(3) / 2 * a / (1 + 2 * R),
                     transient(obs, depths, math.sqrt(981.0 / float(geo.split('_d')[1]))), obs[('trapped_fraction', '-')][0]))
    rows.sort()
    print(f"# {'contacts':<12} {'geometry':<10} {'a':>6} {'R':>6} {'d_eff':>6}  {'vy*':>13} {'curve':>6} {'ratio':>6}"
          f"  {'lx/L':>13} {'model':>6} {'ratio':>6}  {'c':>7} {'trapped':>7}")
    for (c, deff, geo, a, R, v, dv, law, l, dl, model, tc, tr) in rows:
        print(f"  {c:<12} {geo:<10} {a:6.3f} {R:6.3f} {deff:6.3f}  {v:6.3f} ± {dv:4.3f} {law:6.3f} {v / law:6.3f}"
              f"  {l:6.2f} ± {dl:4.2f} {model:6.2f} {l / model:6.2f}  {tc:7.3f} {tr:7.4f}")
    return 0


if __name__ == '__main__':
    sys.exit(main())
