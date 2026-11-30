#!/usr/bin/env python3
"""Preregistered tests of stage T8 (do the narrow obstacle pairs explain the piling gap left by block and triplets?).

    confirm.py --t7 DIR --t8 DIR [--arrays runs/arrays/t8] [--output FILE]
    confirm.py --selftest

--t7 holds the runs of T7 (stealthy, tlo and fluid arr030-077), --t8 those of scripts/sweeps/t8.toml (stealthy and tlo arr078-125,
tnr arr030-125); together, 96 arrangements per class (the fluid of T7 enters only the descriptive part). Read with the loader of
scripts/b1/flow.py; Welch 95 % intervals over the arrangements.

  T8a (primary) At Phi = 0.01, pile(tnr) - pile(stealthy). Two verdicts, both reported: "gap exists" if the lower limit is above 0;
      "gap below G" if the upper limit is below G = 0.023 (the threshold of T6d and T7a). Neither: inconclusive.
  T8b At Phi = 0.01, pile(tlo) - pile(tnr): "narrow pairs reduce piling" if the lower limit is above 0; else inconclusive.
  T8c The same as T8a at Phi = 0.03.
Always, descriptive: tlo - stealthy (T7a with 96 arrangements), T_inf differences at both Phi; tlo - tnr paired by the parent fluid
(same index); with --arrays, the structure table of scripts/t6/structure.py per class (the manipulation check).
"""
import argparse
import math
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts' / 'b1'))
import flow  # noqa: E402

F_PILE, F_T = 0.01, 0.03
G = 0.023
CLASSES = ('stealthy', 'tlo', 'tnr')
OLD, NEW = range(30, 78), range(78, 126)


def values(runs, cls, rate, key):
    return [r[key] for r in runs if r['cls'] == cls and r['rate'] == rate and np.isfinite(r.get(key, math.nan))]


def gap_verdict(v):
    flags = (['gap exists'] if v[1] > 0 else []) + (['gap below G'] if v[2] < G else [])
    return ', '.join(flags) or 'inconclusive'


def tests(runs):
    a = flow.welch_interval(values(runs, 'tnr', F_PILE, 'pile'), values(runs, 'stealthy', F_PILE, 'pile'))
    b = flow.welch_interval(values(runs, 'tlo', F_PILE, 'pile'), values(runs, 'tnr', F_PILE, 'pile'))
    c = flow.welch_interval(values(runs, 'tnr', F_T, 'pile'), values(runs, 'stealthy', F_T, 'pile'))
    return {'T8a': (a, gap_verdict(a)), 'T8b': (b, 'narrow pairs reduce piling' if b[1] > 0 else 'inconclusive'),
            'T8c': (c, gap_verdict(c))}


def paired(runs, rate):
    x = {r['idx']: r['pile'] for r in runs if r['cls'] == 'tlo' and r['rate'] == rate}
    y = {r['idx']: r['pile'] for r in runs if r['cls'] == 'tnr' and r['rate'] == rate}
    d = np.array([x[i] - y[i] for i in sorted(set(x) & set(y))])
    return flow.t_interval(d), len(d)


def report(runs, struct=None):
    res = tests(runs)
    f = lambda v: f'{v[0]:+.4f} [{v[1]:+.4f}, {v[2]:+.4f}]'  # noqa: E731
    n = {c: len({r['idx'] for r in runs if r['cls'] == c}) for c in CLASSES}
    lines = [f'# T8: {len(runs)} runs; arrangements ' + ', '.join(f'{k} {v}' for k, v in n.items()), '# preregistered tests',
             f'T8a {res["T8a"][1]}: pile(tnr) - pile(stealthy) at Phi = {F_PILE:g}, G = {G:g}: {f(res["T8a"][0])}',
             f'T8b {res["T8b"][1]}: pile(tlo) - pile(tnr) at Phi = {F_PILE:g}: {f(res["T8b"][0])}',
             f'T8c {res["T8c"][1]}: pile(tnr) - pile(stealthy) at Phi = {F_T:g}, G = {G:g}: {f(res["T8c"][0])}',
             '# descriptive: differences per Phi (Welch); tlo - tnr paired by parent fluid; means T T_inf pile per class']
    pairs = {'tlo-stealthy': ('tlo', 'stealthy'), 'tnr-stealthy': ('tnr', 'stealthy'), 'tlo-tnr': ('tlo', 'tnr')}
    for rate in sorted({r['rate'] for r in runs}):
        for key in ('pile', 'T_inf'):
            d = {k: flow.welch_interval(values(runs, x, rate, key), values(runs, y, rate, key)) for k, (x, y) in pairs.items()}
            lines.append(f'Phi {rate:g} {key}: ' + ' | '.join(f'{k} {f(v)}' for k, v in d.items()))
        p, m = paired(runs, rate)
        lines.append(f'   tlo - tnr pile, paired by parent fluid ({m} pairs): {f(p)}')
        lines.append('   means: ' + ' | '.join(f'{c} {np.mean(values(runs, c, rate, "T")):.3f} {np.mean(values(runs, c, rate, "T_inf")):.3f} '
                                             f'{np.mean(values(runs, c, rate, "pile")):.3f}' for c in CLASSES))
    if struct:
        lines.append('# manipulation check: structure per class (scripts/t6/structure.py, reference units)')
        lines += struct
    return '\n'.join(lines) + '\n'


def structure(arrays):
    """The table of scripts/t6/structure.py (descriptors, tri_share, class-mean g(r) distances) for the four classes."""
    cmd = [sys.executable, str(ROOT / 'scripts/t6/structure.py')]
    for c in ('stealthy', 'fluid', 'tlo', 'tnr'):
        cmd += ['--class', c, str(Path(arrays) / c / '*.obs')]
    return subprocess.run(cmd, capture_output=True, text=True, check=True).stdout.splitlines()


def selftest():
    rng = np.random.default_rng(12)

    def synth(gap_tnr, gap_tlo):
        runs = []
        for c, base in (('stealthy', 0.168), ('tlo', 0.168 + gap_tlo), ('tnr', 0.168 + gap_tnr)):
            for i in [*OLD, *NEW]:
                for rate in (0.01, 0.03):
                    pile = base + (0.11 if rate == 0.03 else 0.0) + 0.03 * rng.standard_normal()
                    t = 0.9 + 0.013 * rng.standard_normal()
                    runs.append(dict(cls=c, idx=i, rate=rate, T=t, T_inf=t, pile=pile))
        return runs
    closed, kept = tests(synth(0.0, 0.03)), tests(synth(0.03, 0.03))
    ok = (closed['T8a'][1] == 'gap below G' and closed['T8b'][1] == 'narrow pairs reduce piling'
          and kept['T8a'][1] == 'gap exists' and kept['T8b'][1] == 'inconclusive')
    print('selftest', 'passed' if ok else 'FAILED')
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--t7')
    ap.add_argument('--t8')
    ap.add_argument('--arrays')
    ap.add_argument('--output')
    ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    if not (a.t7 and a.t8):
        ap.error('--t7 and --t8 are required')
    old = [r for r in flow.load([a.t7], True) if r['d'] == 1.2 and r['cls'] in ('stealthy', 'tlo') and r['idx'] in OLD]
    new = [r for r in flow.load([a.t8], True) if r['d'] == 1.2]
    if any(r['idx'] not in NEW for r in new if r['cls'] != 'tnr') or any(r['idx'] not in OLD and r['idx'] not in NEW for r in new):
        raise SystemExit('--t8 holds runs outside the design')
    text = report(old + new, structure(a.arrays) if a.arrays else None)
    if a.output:
        Path(a.output).write_text(text)
    print(text, end='')
    return 0


if __name__ == '__main__':
    sys.exit(main())
