#!/usr/bin/env python3
"""Preregistered tests of stage T6 (causal test of the obstacle triplets: fluid with the block of the stealthy and few or many trap
holders joined to a third obstacle, in the dense flow of B1C, d' = 1.2).

    confirm.py --b1c DIR --t5 DIR --t6 DIR [--output FILE]
    confirm.py --selftest

--b1c holds the runs of scripts/sweeps/b1c.toml (stealthy and fluid), --t5 those of t5.toml (blo, bhi), --t6 those of t6.toml (tlo, thi),
16 arrangements each. Read with the loader of scripts/b1/flow.py; Welch 95 % intervals over the arrangements.

  T6a (primary) At Phi = 0.01, pile(tlo) - pile(thi). Supported (fewer triplets, less piling at the same block) if the upper limit is
      below 0; refuted if the lower limit is above 0; else inconclusive.
  T6b At Phi = 0.03, T_inf(tlo) - T_inf(thi). Supported if the lower limit is above 0; refuted if the upper limit is below 0.
  T6c At Phi = 0.01, pile(tlo) - pile(blo): removing the triplets of blo at its block. Supported if the upper limit is below 0; refuted
      if the lower limit is above 0.
  T6d At Phi = 0.01, the remaining gap pile(tlo) - pile(stealthy), against G = half of pile(blo) - pile(stealthy) in T5 (0.023).
      Closed if the upper limit is below G; not closed if the lower limit is above G; else inconclusive.
Always, descriptive: the same differences at every Phi, T, T_inf and pile per class and Phi.
"""
import argparse
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'b1'))
import flow  # noqa: E402

F_T, F_PILE = 0.03, 0.01
G = 0.023
CLASSES = ('stealthy', 'tlo', 'blo', 'thi', 'fluid', 'bhi')


def values(runs, cls, rate, key):
    return [r[key] for r in runs if r['cls'] == cls and r['rate'] == rate and np.isfinite(r.get(key, math.nan))]


def tests(runs):
    a = flow.welch_interval(values(runs, 'tlo', F_PILE, 'pile'), values(runs, 'thi', F_PILE, 'pile'))
    b = flow.welch_interval(values(runs, 'tlo', F_T, 'T_inf'), values(runs, 'thi', F_T, 'T_inf'))
    c = flow.welch_interval(values(runs, 'tlo', F_PILE, 'pile'), values(runs, 'blo', F_PILE, 'pile'))
    d = flow.welch_interval(values(runs, 'tlo', F_PILE, 'pile'), values(runs, 'stealthy', F_PILE, 'pile'))
    return {'T6a': (a, 'supported' if a[2] < 0 else 'refuted' if a[1] > 0 else 'inconclusive'),
            'T6b': (b, 'supported' if b[1] > 0 else 'refuted' if b[2] < 0 else 'inconclusive'),
            'T6c': (c, 'supported' if c[2] < 0 else 'refuted' if c[1] > 0 else 'inconclusive'),
            'T6d': (d, 'closed' if d[2] < G else 'not closed' if d[1] > G else 'inconclusive')}


def report(runs):
    res = tests(runs)
    f = lambda v: f'{v[0]:+.4f} [{v[1]:+.4f}, {v[2]:+.4f}]'  # noqa: E731
    n = {c: len({r['idx'] for r in runs if r['cls'] == c}) for c in CLASSES}
    lines = [f'# T6: {len(runs)} runs; arrangements ' + ', '.join(f'{k} {v}' for k, v in n.items()), '# preregistered tests',
             f'T6a {res["T6a"][1]}: pile(tlo) - pile(thi) at Phi = {F_PILE:g}: {f(res["T6a"][0])}',
             f'T6b {res["T6b"][1]}: T_inf(tlo) - T_inf(thi) at Phi = {F_T:g}: {f(res["T6b"][0])}',
             f'T6c {res["T6c"][1]}: pile(tlo) - pile(blo) at Phi = {F_PILE:g}: {f(res["T6c"][0])}',
             f'T6d {res["T6d"][1]}: pile(tlo) - pile(stealthy) at Phi = {F_PILE:g}, against G = {G:g}: {f(res["T6d"][0])}',
             '# descriptive: per Phi, differences of T_inf and pile; means T T_inf pile per class']
    pairs = {'tlo-thi': ('tlo', 'thi'), 'tlo-blo': ('tlo', 'blo'), 'tlo-stealthy': ('tlo', 'stealthy'), 'blo-thi': ('blo', 'thi')}
    for rate in sorted({r['rate'] for r in runs}):
        for key in ('T_inf', 'pile'):
            d = {k: flow.welch_interval(values(runs, x, rate, key), values(runs, y, rate, key)) for k, (x, y) in pairs.items()}
            lines.append(f'Phi {rate:g} {key}: ' + ' | '.join(f'{k} {f(v)}' for k, v in d.items()))
        lines.append('   means: ' + ' | '.join(f'{c} {np.mean(values(runs, c, rate, "T")):.3f} {np.mean(values(runs, c, rate, "T_inf")):.3f} '
                                             f'{np.mean(values(runs, c, rate, "pile")):.3f}' for c in CLASSES if values(runs, c, rate, 'T')))
    return '\n'.join(lines) + '\n'


def selftest():
    rng = np.random.default_rng(8)

    def synth(slope):
        runs = []
        tri = {'stealthy': 0.026, 'tlo': 0.026, 'blo': 0.074, 'thi': 0.15, 'fluid': 0.089, 'bhi': 0.10}
        for c, t3 in tri.items():
            for i in range(16):
                for rate, base in ((0.01, 0.90), (0.03, 0.85), (0.1, 0.66)):
                    pile = 0.16 + slope * (t3 - 0.026) + 0.02 * rng.standard_normal()
                    t = base - 0.3 * slope * (t3 - 0.026) + 0.012 * rng.standard_normal()
                    runs.append(dict(cls=c, idx=i, rate=rate, T=t, T_inf=t, pile=pile))
        return runs

    yes = tests(synth(0.7))
    no = tests(synth(-0.7))
    ok = (yes['T6a'][1] == 'supported' and yes['T6b'][1] == 'supported' and yes['T6c'][1] == 'supported' and yes['T6d'][1] == 'closed'
          and no['T6a'][1] == 'refuted' and no['T6b'][1] == 'refuted' and no['T6c'][1] == 'refuted')
    print('selftest', 'passed' if ok else 'FAILED')
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--b1c')
    ap.add_argument('--t5')
    ap.add_argument('--t6')
    ap.add_argument('--output')
    ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    if not (a.b1c and a.t5 and a.t6):
        ap.error('--b1c, --t5 and --t6 are required')
    runs = [r for r in flow.load([a.b1c, a.t5, a.t6], True) if r['d'] == 1.2]
    text = report(runs)
    if a.output:
        Path(a.output).write_text(text)
    print(text, end='')
    return 0


if __name__ == '__main__':
    sys.exit(main())
