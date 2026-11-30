#!/usr/bin/env python3
"""Preregistered tests of stage B1C (stealthy against its matched fluid in dense flow, d' = 1.2).

    confirm.py --runs DIR [DIR ...] [--output FILE]
    confirm.py --selftest

DIR holds the run directories of scripts/sweeps/b1c.toml (params.in, trajectories.dat, state.dat, log.out); they are read with the
loader of scripts/b1/flow.py (T_inf: fraction that leave among the last 40 % of the fed grains; pile: share of the grains trapped at
the end that touch another trapped grain). Every arrangement is new (none used in B1 or its pilot): there is no development half.

  C1  (primary) At Phi = 0.03, Delta = mean T_inf(stealthy) - mean T_inf(fluid), Welch 95 % interval over the arrangements.
      Supported if the lower limit is above 0; refuted if the upper limit is below 0; else inconclusive.
  C2  The advantage grows with the flux: per arrangement, s = T_inf(Phi = 0.1) - T_inf(Phi = 0.01); D = mean s(stealthy) - mean
      s(fluid), Welch interval. Supported if the lower limit is above 0; refuted if the upper limit is below 0; else inconclusive.
  C3  Mechanism: at Phi = 0.01, pile(stealthy) - pile(fluid), Welch interval. Supported if the upper limit is below 0; refuted if
      the lower limit is above 0; else inconclusive.
Always, descriptive: Delta at every Phi, T, T_inf and pile per class and Phi.
"""
import argparse
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'b1'))
import flow  # noqa: E402

F_PRIMARY, F_LOW, F_HIGH = 0.03, 0.01, 0.1


def by(runs, cls, rate, key):
    return {r['idx']: r[key] for r in runs if r['cls'] == cls and r['rate'] == rate and np.isfinite(r.get(key, math.nan))}


def tests(runs):
    out = {}
    st, fl = by(runs, 'stealthy', F_PRIMARY, 'T_inf'), by(runs, 'fluid', F_PRIMARY, 'T_inf')
    c1 = flow.welch_interval(list(st.values()), list(fl.values()))
    out['C1'] = (c1, 'supported' if c1[1] > 0 else 'refuted' if c1[2] < 0 else 'inconclusive')

    def slopes(cls):
        lo, hi = by(runs, cls, F_LOW, 'T_inf'), by(runs, cls, F_HIGH, 'T_inf')
        return [hi[i] - lo[i] for i in lo if i in hi]
    c2 = flow.welch_interval(slopes('stealthy'), slopes('fluid'))
    out['C2'] = (c2, 'supported' if c2[1] > 0 else 'refuted' if c2[2] < 0 else 'inconclusive')
    ps, pf = by(runs, 'stealthy', F_LOW, 'pile'), by(runs, 'fluid', F_LOW, 'pile')
    c3 = flow.welch_interval(list(ps.values()), list(pf.values()))
    out['C3'] = (c3, 'supported' if c3[2] < 0 else 'refuted' if c3[1] > 0 else 'inconclusive')
    return out


def report(runs):
    res = tests(runs)
    f = lambda v: f'{v[0]:+.4f} [{v[1]:+.4f}, {v[2]:+.4f}]'  # noqa: E731
    n = {c: len({r['idx'] for r in runs if r['cls'] == c}) for c in ('stealthy', 'fluid')}
    lines = [f'# B1C: {len(runs)} runs; arrangements stealthy {n["stealthy"]}, fluid {n["fluid"]}', '# preregistered tests',
             f'C1 {res["C1"][1]}: T_inf(stealthy) - T_inf(fluid) at Phi = {F_PRIMARY:g}: {f(res["C1"][0])}',
             f'C2 {res["C2"][1]}: slope difference (Phi {F_HIGH:g} - {F_LOW:g}): {f(res["C2"][0])}',
             f'C3 {res["C3"][1]}: pile(stealthy) - pile(fluid) at Phi = {F_LOW:g}: {f(res["C3"][0])}',
             '# descriptive', '# Phi Delta_T_inf [95 %] | class T T_inf pile (means)']
    for rate in sorted({r['rate'] for r in runs}):
        d = flow.welch_interval(list(by(runs, 'stealthy', rate, 'T_inf').values()), list(by(runs, 'fluid', rate, 'T_inf').values()))
        cells = ' | '.join(f'{c} {np.mean(list(by(runs, c, rate, "T").values())):.3f} {np.mean(list(by(runs, c, rate, "T_inf").values())):.3f} '
                           f'{np.nanmean(list(by(runs, c, rate, "pile").values())):.2f}' for c in ('stealthy', 'fluid'))
        lines.append(f'{rate:g} {f(d)} | {cells}')
    return '\n'.join(lines) + '\n'


def selftest():
    rng = np.random.default_rng(5)

    def synth(adv, slope_adv, pile_adv):
        runs = []
        for c in ('stealthy', 'fluid'):
            for i in range(16):
                for rate, base in ((0.01, 0.88), (0.03, 0.83), (0.1, 0.62)):
                    extra = (adv + slope_adv * (rate - 0.03) / 0.07) if c == 'stealthy' else 0.0
                    t = base + extra + 0.02 * rng.standard_normal()
                    pile = 0.3 + (pile_adv if c == 'stealthy' else 0) + 0.03 * rng.standard_normal()
                    runs.append(dict(cls=c, idx=i, rate=rate, T=t, T_inf=t, pile=pile))
        return runs

    r1 = tests(synth(0.04, 0.03, -0.15))
    r2 = tests(synth(-0.04, -0.06, 0.15))
    ok = all(r1[k][1] == 'supported' for k in r1) and all(r2[k][1] == 'refuted' for k in r2)
    print('selftest', 'passed' if ok else 'FAILED')
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--runs', nargs='+')
    ap.add_argument('--output')
    ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    if not a.runs:
        ap.error('--runs is required')
    runs = flow.load(a.runs, True)
    text = report(runs)
    if a.output:
        Path(a.output).write_text(text)
    print(text, end='')
    return 0


if __name__ == '__main__':
    sys.exit(main())
