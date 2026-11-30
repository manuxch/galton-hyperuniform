#!/usr/bin/env python3
"""Preregistered tests of stage T7 (does the piling gap between the stealthy and tlo exist?).

    confirm.py --t7 DIR [--b1c DIR --t6 DIR] [--arrays runs/arrays/t7] [--output FILE]
    confirm.py --selftest

--t7 holds the runs of scripts/sweeps/t7.toml: stealthy, fluid and tlo, 48 new arrangements each (arr030-077), Phi = 0.01 and 0.03. The
tests use only these runs (an independent replication of what T6 suggested); --b1c and --t6 add the 16 earlier arrangements per class
to the descriptive pooled estimate. Read with the loader of scripts/b1/flow.py; Welch 95 % intervals over the arrangements.

  T7a (primary) At Phi = 0.01, pile(tlo) - pile(stealthy). Two verdicts, both reported: "gap exists" if the lower limit is above 0;
      "gap below G" if the upper limit is below G = 0.023 (half the piling gap between blo and the stealthy in T5). Neither:
      inconclusive.
  T7b The same at Phi = 0.03.
  T7c At Phi = 0.03, T_inf(stealthy) - T_inf(tlo) against H = 0.0145 (half the B1C advantage, the threshold of T5c). "Explained" if
      the upper limit is below H; "not explained" if the lower limit is above H; else inconclusive.
Always, descriptive: stealthy - fluid (replication of the B1C advantage) and tlo - fluid in pile and T_inf at both Phi; the share of the
piling advantage left in tlo, (tlo - stealthy) / (fluid - stealthy); T7a pooled with the 16 arrangements of B1C and T6; with --arrays,
the within-class correlation over arrangements of the pile share at Phi = 0.01 with blockable (scripts/hp3/level3.py), exploratory.
"""
import argparse
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts' / 'b1'))
import flow  # noqa: E402

F_PILE, F_T = 0.01, 0.03
G, H = 0.023, 0.0145
CLASSES = ('stealthy', 'tlo', 'fluid')
NEW = range(30, 78)


def values(runs, cls, rate, key):
    return [r[key] for r in runs if r['cls'] == cls and r['rate'] == rate and np.isfinite(r.get(key, math.nan))]


def gap_verdict(v):
    flags = (['gap exists'] if v[1] > 0 else []) + (['gap below G'] if v[2] < G else [])
    return ', '.join(flags) or 'inconclusive'


def tests(runs):
    a = flow.welch_interval(values(runs, 'tlo', F_PILE, 'pile'), values(runs, 'stealthy', F_PILE, 'pile'))
    b = flow.welch_interval(values(runs, 'tlo', F_T, 'pile'), values(runs, 'stealthy', F_T, 'pile'))
    c = flow.welch_interval(values(runs, 'stealthy', F_T, 'T_inf'), values(runs, 'tlo', F_T, 'T_inf'))
    return {'T7a': (a, gap_verdict(a)), 'T7b': (b, gap_verdict(b)),
            'T7c': (c, 'explained' if c[2] < H else 'not explained' if c[1] > H else 'inconclusive')}


def report(new, pooled=None, blockable=None):
    res = tests(new)
    f = lambda v: f'{v[0]:+.4f} [{v[1]:+.4f}, {v[2]:+.4f}]'  # noqa: E731
    n = {c: len({r['idx'] for r in new if r['cls'] == c}) for c in CLASSES}
    lines = [f'# T7: {len(new)} runs; arrangements ' + ', '.join(f'{k} {v}' for k, v in n.items()), '# preregistered tests (new arrangements only)',
             f'T7a {res["T7a"][1]}: pile(tlo) - pile(stealthy) at Phi = {F_PILE:g}, G = {G:g}: {f(res["T7a"][0])}',
             f'T7b {res["T7b"][1]}: pile(tlo) - pile(stealthy) at Phi = {F_T:g}, G = {G:g}: {f(res["T7b"][0])}',
             f'T7c {res["T7c"][1]}: T_inf(stealthy) - T_inf(tlo) at Phi = {F_T:g}, against H = {H:g}: {f(res["T7c"][0])}',
             '# descriptive (new arrangements): differences per Phi; means T T_inf pile per class']
    pairs = {'tlo-stealthy': ('tlo', 'stealthy'), 'fluid-stealthy': ('fluid', 'stealthy'), 'fluid-tlo': ('fluid', 'tlo')}
    for rate in sorted({r['rate'] for r in new}):
        for key in ('pile', 'T_inf'):
            d = {k: flow.welch_interval(values(new, x, rate, key), values(new, y, rate, key)) for k, (x, y) in pairs.items()}
            lines.append(f'Phi {rate:g} {key}: ' + ' | '.join(f'{k} {f(v)}' for k, v in d.items()))
        m = {c: np.mean(values(new, c, rate, 'pile')) for c in CLASSES}
        lines.append(f'   share of the piling advantage left in tlo: {(m["tlo"] - m["stealthy"]) / (m["fluid"] - m["stealthy"]):.2f}')
        lines.append('   means: ' + ' | '.join(f'{c} {np.mean(values(new, c, rate, "T")):.3f} {np.mean(values(new, c, rate, "T_inf")):.3f} '
                                             f'{np.mean(values(new, c, rate, "pile")):.3f}' for c in CLASSES if values(new, c, rate, 'T')))
    if pooled:
        p = flow.welch_interval(values(pooled, 'tlo', F_PILE, 'pile'), values(pooled, 'stealthy', F_PILE, 'pile'))
        npl = {c: len(values(pooled, c, F_PILE, 'pile')) for c in ('tlo', 'stealthy')}
        lines.append(f'# descriptive, pooled with B1C and T6 ({npl["tlo"]} tlo, {npl["stealthy"]} stealthy): pile(tlo) - pile(stealthy) at '
                     f'Phi = {F_PILE:g}: {f(p)}')
    if blockable:
        lines.append('# exploratory: within-class correlation over arrangements of pile (Phi 0.01) with blockable (Pearson r, n)')
        for c in CLASSES:
            pts = [(blockable[(c, r['idx'])], r['pile']) for r in new if r['cls'] == c and r['rate'] == F_PILE and (c, r['idx']) in blockable]
            if len(pts) > 3:
                x, y = np.array(pts).T
                lines.append(f'{c}: r = {np.corrcoef(x, y)[0, 1]:+.3f}, n = {len(pts)}, blockable mean {x.mean():.4f}')
    return '\n'.join(lines) + '\n'


def blockable_of(arrays):
    sys.path.insert(0, str(ROOT / 'scripts' / 'hp3'))
    import level3
    out = {}
    for c in CLASSES:
        for f in sorted((Path(arrays) / c).glob('*.obs')):
            out[(c, int(f.stem.split('_arr')[1][:3]))] = level3.describe(f)['blockable']
    return out


def selftest():
    rng = np.random.default_rng(11)

    def synth(gap):
        runs = []
        for c, base in (('stealthy', 0.163), ('tlo', 0.163 + gap), ('fluid', 0.30)):
            for i in NEW:
                for rate, tb in ((0.01, 0.90), (0.03, 0.87)):
                    pile = base + (0.11 if rate == 0.03 else 0.0) + 0.025 * rng.standard_normal()
                    t = tb - (0.3 * gap if c == 'tlo' else 0.03 if c == 'fluid' else 0.0) + 0.015 * rng.standard_normal()
                    runs.append(dict(cls=c, idx=i, rate=rate, T=t, T_inf=t, pile=pile))
        return runs
    big, none = tests(synth(0.05)), tests(synth(0.0))
    ok = (big['T7a'][1] == 'gap exists' and big['T7b'][1] == 'gap exists' and none['T7a'][1] == 'gap below G'
          and none['T7c'][1] == 'explained')
    print('selftest', 'passed' if ok else 'FAILED')
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--t7')
    ap.add_argument('--b1c')
    ap.add_argument('--t6')
    ap.add_argument('--arrays')
    ap.add_argument('--output')
    ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    if not a.t7:
        ap.error('--t7 is required')
    new = [r for r in flow.load([a.t7], True) if r['d'] == 1.2]
    if any(r['idx'] not in NEW for r in new):
        raise SystemExit('--t7 holds runs outside arr030-077')
    pooled = None
    if a.b1c and a.t6:
        old = [r for r in flow.load([a.b1c, a.t6], True) if r['d'] == 1.2 and r['cls'] in ('stealthy', 'tlo')]
        pooled = new + old
    text = report(new, pooled, blockable_of(a.arrays) if a.arrays else None)
    if a.output:
        Path(a.output).write_text(text)
    print(text, end='')
    return 0


if __name__ == '__main__':
    sys.exit(main())
