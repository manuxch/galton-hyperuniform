#!/usr/bin/env python3
"""Preregistered tests of stage T4 (stealthy with long-range density noise in the dense flow of B1C, d' = 1.2).

    confirm.py --b1c DIR --t4 DIR [--output FILE]
    confirm.py --selftest

--b1c holds the run directories of scripts/sweeps/b1c.toml (stealthy and fluid, 16 arrangements each), --t4 those of
scripts/sweeps/t4.toml (lr20, lr5, lr2.5: the same 16 stealthy arrangements with S(k) raised to the fluid level, 0.023, at wavelengths
above 20, 5 and 2.5 mean spacings). Read with the loader of scripts/b1/flow.py. Each lr arrangement is paired with the stealthy
arrangement it comes from.

  T4a (primary) lr20 at Phi = 0.03: paired difference D = T_inf(lr20) - T_inf(stealthy), t 95 % interval over the 16 pairs, against
      H = 0.0145 (half the advantage of stealthy over the fluid confirmed in B1C). Kept (the large-scale hyperuniformity is not what gives
      the advantage: less than half of it is lost) if the lower limit is above -H; lost (more than half is lost) if the upper limit is
      below -H; else inconclusive.
  T4b The same for lr5 (hyperuniformity removed at every wavelength above 5 mean spacings).
Always, descriptive: the paired differences of lr2.5 too, every Phi, the share of the advantage kept, (lr - fluid) / (stealthy - fluid),
and T, T_inf and pile per class and Phi.
"""
import argparse
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'b1'))
import flow  # noqa: E402

F_PRIMARY = 0.03
H = 0.0145
LR = ('lr20', 'lr5', 'lr2.5')


def by(runs, cls, rate, key):
    return {r['idx']: r[key] for r in runs if r['cls'] == cls and r['rate'] == rate and np.isfinite(r.get(key, math.nan))}


def paired(runs, cls, rate, key='T_inf'):
    a, b = by(runs, cls, rate, key), by(runs, 'stealthy', rate, key)
    return flow.t_interval([a[i] - b[i] for i in a if i in b])


def verdict(iv):
    return 'kept' if iv[1] > -H else 'lost' if iv[2] < -H else 'inconclusive'


def tests(runs):
    a, b = paired(runs, 'lr20', F_PRIMARY), paired(runs, 'lr5', F_PRIMARY)
    return {'T4a': (a, verdict(a)), 'T4b': (b, verdict(b))}


def report(runs):
    res = tests(runs)
    f = lambda v: f'{v[0]:+.4f} [{v[1]:+.4f}, {v[2]:+.4f}]'  # noqa: E731
    n = {c: len({r['idx'] for r in runs if r['cls'] == c}) for c in ('stealthy', 'fluid') + LR}
    lines = [f'# T4: {len(runs)} runs; arrangements ' + ', '.join(f'{k} {v}' for k, v in n.items()), '# preregistered tests',
             f'T4a {res["T4a"][1]}: T_inf(lr20) - T_inf(stealthy), paired, Phi = {F_PRIMARY:g}, against -H = {-H:g}: {f(res["T4a"][0])}',
             f'T4b {res["T4b"][1]}: T_inf(lr5) - T_inf(stealthy), paired, Phi = {F_PRIMARY:g}, against -H = {-H:g}: {f(res["T4b"][0])}',
             '# descriptive: per Phi, paired lr - stealthy for each cutoff; stealthy - fluid (Welch); share kept; means T T_inf pile']
    for rate in sorted({r['rate'] for r in runs}):
        st = flow.welch_interval(list(by(runs, 'stealthy', rate, 'T_inf').values()), list(by(runs, 'fluid', rate, 'T_inf').values()))
        fl = np.mean(list(by(runs, 'fluid', rate, 'T_inf').values()))
        cells = [f'stealthy-fluid {f(st)}']
        for c in LR:
            d = paired(runs, c, rate)
            kept = (np.mean(list(by(runs, c, rate, 'T_inf').values())) - fl) / st[0] if st[0] else math.nan
            cells.append(f'{c} {f(d)} kept {kept:.2f}')
        lines.append(f'Phi {rate:g}: ' + ' | '.join(cells))
        lines.append('   means: ' + ' | '.join(
            f'{c} {np.mean(list(by(runs, c, rate, "T").values())):.3f} {np.mean(list(by(runs, c, rate, "T_inf").values())):.3f} '
            f'{np.nanmean(list(by(runs, c, rate, "pile").values())):.2f}' for c in ('stealthy', 'fluid') + LR))
    return '\n'.join(lines) + '\n'


def selftest():
    rng = np.random.default_rng(4)

    def synth(shift20, shift5):
        runs = []
        for i in range(16):
            arr = 0.009 * rng.standard_normal()
            for rate, base in ((0.01, 0.886), (0.03, 0.840), (0.1, 0.639)):
                for c, s in (('stealthy', 0.029), ('lr20', 0.029 + shift20), ('lr5', 0.029 + shift5), ('lr2.5', 0.0)):
                    t = base + s + arr + 0.005 * rng.standard_normal()
                    runs.append(dict(cls=c, idx=i, rate=rate, T=t, T_inf=t, pile=0.2))
                t = base + 0.02 * rng.standard_normal()
                runs.append(dict(cls='fluid', idx=i, rate=rate, T=t, T_inf=t, pile=0.3))
        return runs

    keep = tests(synth(0.0, 0.0))
    lose = tests(synth(-0.03, -0.03))
    ok = all(v[1] == 'kept' for v in keep.values()) and all(v[1] == 'lost' for v in lose.values())
    print('selftest', 'passed' if ok else 'FAILED')
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--b1c')
    ap.add_argument('--t4')
    ap.add_argument('--output')
    ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    if not (a.b1c and a.t4):
        ap.error('--b1c and --t4 are required')
    runs = [r for r in flow.load([a.b1c, a.t4], True) if r['d'] == 1.2]
    text = report(runs)
    if a.output:
        Path(a.output).write_text(text)
    print(text, end='')
    return 0


if __name__ == '__main__':
    sys.exit(main())
