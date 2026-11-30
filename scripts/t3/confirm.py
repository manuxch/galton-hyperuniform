#!/usr/bin/env python3
"""Preregistered tests of stage T3 (trap-separated fluid in the dense flow of B1C, d' = 1.2).

    confirm.py --b1c DIR --t3 DIR [--output FILE]
    confirm.py --selftest

--b1c holds the run directories of scripts/sweeps/b1c.toml (stealthy and fluid, 16 arrangements each), --t3 those of
scripts/sweeps/t3.toml (trap-separated fluid, 32 arrangements); both are read with the loader of scripts/b1/flow.py (T_inf: fraction that
leave among the last 40 % of the fed grains; pile: share of the grains trapped at the end that touch another trapped grain). Welch 95 %
intervals over the arrangements.

  T3a (primary) At Phi = 0.03, T_inf(sep) - T_inf(fluid). Supported (separating the traps of the fluid lets more through) if the lower
      limit is above 0; refuted if the upper limit is below 0; else inconclusive.
  T3b At Phi = 0.03, the gap T_inf(stealthy) - T_inf(sep), against H = 0.0145, half the advantage of the stealthy confirmed in B1C (C1,
      +0.029). Explained (less than half the advantage remains once the traps are apart) if the upper limit is below H; not explained
      (more than half remains: the stealthy has something else) if the lower limit is above H; else inconclusive.
  T3c At Phi = 0.01, pile(sep) - pile(fluid). Supported (fewer piles) if the upper limit is below 0; refuted if the lower limit is above
      0; else inconclusive.
Always, descriptive: the three differences and the share of the stealthy advantage recovered, (sep - fluid) / (stealthy - fluid), at
every Phi; T, T_inf and pile per class and Phi.
"""
import argparse
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'b1'))
import flow  # noqa: E402

F_PRIMARY, F_LOW = 0.03, 0.01
H = 0.0145


def values(runs, cls, rate, key):
    return [r[key] for r in runs if r['cls'] == cls and r['rate'] == rate and np.isfinite(r.get(key, math.nan))]


def tests(runs):
    out = {}
    a = flow.welch_interval(values(runs, 'sep', F_PRIMARY, 'T_inf'), values(runs, 'fluid', F_PRIMARY, 'T_inf'))
    out['T3a'] = (a, 'supported' if a[1] > 0 else 'refuted' if a[2] < 0 else 'inconclusive')
    b = flow.welch_interval(values(runs, 'stealthy', F_PRIMARY, 'T_inf'), values(runs, 'sep', F_PRIMARY, 'T_inf'))
    out['T3b'] = (b, 'explained' if b[2] < H else 'not explained' if b[1] > H else 'inconclusive')
    c = flow.welch_interval(values(runs, 'sep', F_LOW, 'pile'), values(runs, 'fluid', F_LOW, 'pile'))
    out['T3c'] = (c, 'supported' if c[2] < 0 else 'refuted' if c[1] > 0 else 'inconclusive')
    return out


def report(runs):
    res = tests(runs)
    f = lambda v: f'{v[0]:+.4f} [{v[1]:+.4f}, {v[2]:+.4f}]'  # noqa: E731
    n = {c: len({r['idx'] for r in runs if r['cls'] == c}) for c in ('stealthy', 'fluid', 'sep')}
    lines = [f'# T3: {len(runs)} runs; arrangements stealthy {n["stealthy"]}, fluid {n["fluid"]}, sep {n["sep"]}', '# preregistered tests',
             f'T3a {res["T3a"][1]}: T_inf(sep) - T_inf(fluid) at Phi = {F_PRIMARY:g}: {f(res["T3a"][0])}',
             f'T3b {res["T3b"][1]}: T_inf(stealthy) - T_inf(sep) at Phi = {F_PRIMARY:g}, against H = {H:g}: {f(res["T3b"][0])}',
             f'T3c {res["T3c"][1]}: pile(sep) - pile(fluid) at Phi = {F_LOW:g}: {f(res["T3c"][0])}',
             '# descriptive', '# Phi | sep-fluid | stealthy-sep | stealthy-fluid | recovered share | class T T_inf pile (means)']
    for rate in sorted({r['rate'] for r in runs}):
        d = {k: flow.welch_interval(values(runs, x, rate, 'T_inf'), values(runs, y, rate, 'T_inf'))
             for k, (x, y) in {'sf': ('sep', 'fluid'), 'ss': ('stealthy', 'sep'), 'st': ('stealthy', 'fluid')}.items()}
        share = d['sf'][0] / d['st'][0] if d['st'][0] else math.nan
        cells = ' | '.join(f'{c} {np.mean(values(runs, c, rate, "T")):.3f} {np.mean(values(runs, c, rate, "T_inf")):.3f} '
                           f'{np.mean(values(runs, c, rate, "pile")):.2f}' for c in ('stealthy', 'fluid', 'sep'))
        lines.append(f'{rate:g} | {f(d["sf"])} | {f(d["ss"])} | {f(d["st"])} | {share:.2f} | {cells}')
    return '\n'.join(lines) + '\n'


def selftest():
    rng = np.random.default_rng(3)

    def synth(sep_shift, sep_pile):
        runs = []
        for c, n in (('stealthy', 16), ('fluid', 16), ('sep', 32)):
            for i in range(n):
                for rate, base in ((0.01, 0.886), (0.03, 0.840), (0.1, 0.639)):
                    t = base + {'stealthy': 0.029, 'fluid': 0.0, 'sep': sep_shift}[c] + 0.015 * rng.standard_normal()
                    pile = 0.30 + {'stealthy': -0.14, 'fluid': 0.0, 'sep': sep_pile}[c] + 0.03 * rng.standard_normal()
                    runs.append(dict(cls=c, idx=i, rate=rate, T=t, T_inf=t, pile=pile))
        return runs

    full = tests(synth(0.029, -0.14))     # the spacing of the traps is all of it
    none = tests(synth(-0.03, 0.10))      # separating the traps does nothing good
    ok = (full['T3a'][1] == 'supported' and full['T3b'][1] == 'explained' and full['T3c'][1] == 'supported'
          and none['T3a'][1] == 'refuted' and none['T3b'][1] == 'not explained' and none['T3c'][1] == 'refuted')
    print('selftest', 'passed' if ok else 'FAILED')
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--b1c')
    ap.add_argument('--t3')
    ap.add_argument('--output')
    ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    if not (a.b1c and a.t3):
        ap.error('--b1c and --t3 are required')
    runs = [r for r in flow.load([a.b1c, a.t3], True) if r['d'] == 1.2]
    text = report(runs)
    if a.output:
        Path(a.output).write_text(text)
    print(text, end='')
    return 0


if __name__ == '__main__':
    sys.exit(main())
