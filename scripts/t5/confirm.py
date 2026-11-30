#!/usr/bin/env python3
"""Preregistered tests of stage T5 (causal test of `block`: fluid with few and with many passages closed by a trapped grain, in the
dense flow of B1C, d' = 1.2).

    confirm.py --b1c DIR --t5 DIR [--output FILE]
    confirm.py --selftest

--b1c holds the run directories of scripts/sweeps/b1c.toml (stealthy and fluid, 16 arrangements each), --t5 those of
scripts/sweeps/t5.toml (blo and bhi, 16 arrangements each). Read with the loader of scripts/b1/flow.py; Welch 95 % intervals over the
arrangements.

  T5a (primary) At Phi = 0.03, T_inf(blo) - T_inf(bhi). Supported (closing fewer passages lets more grains through) if the lower limit
      is above 0; refuted if the upper limit is below 0; else inconclusive.
  T5b At Phi = 0.01, pile(blo) - pile(bhi). Supported if the upper limit is below 0; refuted if the lower limit is above 0.
  T5c At Phi = 0.03, the gap T_inf(stealthy) - T_inf(blo), against H = 0.0145 (half the advantage of stealthy over the fluid in B1C).
      Explained (a fluid with the block of stealthy keeps less than half of the gap) if the upper limit is below H; not explained if the
      lower limit is above H; else inconclusive.
Always, descriptive: every difference at every Phi, T_inf and pile against block over stealthy, blo, fluid, bhi
(class means, block from runs/arrays), and T, T_inf and pile per class and Phi.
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
CLASSES = ('stealthy', 'blo', 'fluid', 'bhi')


def values(runs, cls, rate, key):
    return [r[key] for r in runs if r['cls'] == cls and r['rate'] == rate and np.isfinite(r.get(key, math.nan))]


def tests(runs):
    a = flow.welch_interval(values(runs, 'blo', F_PRIMARY, 'T_inf'), values(runs, 'bhi', F_PRIMARY, 'T_inf'))
    b = flow.welch_interval(values(runs, 'blo', F_LOW, 'pile'), values(runs, 'bhi', F_LOW, 'pile'))
    c = flow.welch_interval(values(runs, 'stealthy', F_PRIMARY, 'T_inf'), values(runs, 'blo', F_PRIMARY, 'T_inf'))
    return {'T5a': (a, 'supported' if a[1] > 0 else 'refuted' if a[2] < 0 else 'inconclusive'),
            'T5b': (b, 'supported' if b[2] < 0 else 'refuted' if b[1] > 0 else 'inconclusive'),
            'T5c': (c, 'explained' if c[2] < H else 'not explained' if c[1] > H else 'inconclusive')}


def report(runs):
    res = tests(runs)
    f = lambda v: f'{v[0]:+.4f} [{v[1]:+.4f}, {v[2]:+.4f}]'  # noqa: E731
    n = {c: len({r['idx'] for r in runs if r['cls'] == c}) for c in CLASSES}
    lines = [f'# T5: {len(runs)} runs; arrangements ' + ', '.join(f'{k} {v}' for k, v in n.items()), '# preregistered tests',
             f'T5a {res["T5a"][1]}: T_inf(blo) - T_inf(bhi) at Phi = {F_PRIMARY:g}: {f(res["T5a"][0])}',
             f'T5b {res["T5b"][1]}: pile(blo) - pile(bhi) at Phi = {F_LOW:g}: {f(res["T5b"][0])}',
             f'T5c {res["T5c"][1]}: T_inf(stealthy) - T_inf(blo) at Phi = {F_PRIMARY:g}, against H = {H:g}: {f(res["T5c"][0])}',
             '# descriptive: per Phi, blo - bhi, blo - fluid, fluid - bhi, stealthy - blo (T_inf); means T T_inf pile per class']
    for rate in sorted({r['rate'] for r in runs}):
        d = {k: flow.welch_interval(values(runs, x, rate, 'T_inf'), values(runs, y, rate, 'T_inf'))
             for k, (x, y) in {'blo-bhi': ('blo', 'bhi'), 'blo-fluid': ('blo', 'fluid'), 'fluid-bhi': ('fluid', 'bhi'),
                               'stealthy-blo': ('stealthy', 'blo')}.items()}
        lines.append(f'Phi {rate:g}: ' + ' | '.join(f'{k} {f(v)}' for k, v in d.items()))
        lines.append('   means: ' + ' | '.join(f'{c} {np.mean(values(runs, c, rate, "T")):.3f} {np.mean(values(runs, c, rate, "T_inf")):.3f} '
                                             f'{np.mean(values(runs, c, rate, "pile")):.2f}' for c in CLASSES))
    return '\n'.join(lines) + '\n'


def selftest():
    rng = np.random.default_rng(6)

    def synth(slope):
        runs = []
        blocks = {'stealthy': 0.065, 'blo': 0.07, 'fluid': 0.16, 'bhi': 0.24}
        for c, b in blocks.items():
            for i in range(16):
                for rate, base in ((0.01, 0.90), (0.03, 0.85), (0.1, 0.66)):
                    t = base - slope * b + 0.015 * rng.standard_normal()
                    pile = 0.28 + (4 * slope) * b + 0.02 * rng.standard_normal()
                    runs.append(dict(cls=c, idx=i, rate=rate, T=t, T_inf=t, pile=pile))
        return runs

    yes = tests(synth(0.25))
    no = tests(synth(-0.25))
    ok = (yes['T5a'][1] == 'supported' and yes['T5b'][1] == 'supported' and yes['T5c'][1] == 'explained'
          and no['T5a'][1] == 'refuted' and no['T5b'][1] == 'refuted')
    print('selftest', 'passed' if ok else 'FAILED')
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--b1c')
    ap.add_argument('--t5')
    ap.add_argument('--output')
    ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    if not (a.b1c and a.t5):
        ap.error('--b1c and --t5 are required')
    runs = [r for r in flow.load([a.b1c, a.t5], True) if r['d'] == 1.2]
    text = report(runs)
    if a.output:
        Path(a.output).write_text(text)
    print(text, end='')
    return 0


if __name__ == '__main__':
    sys.exit(main())
