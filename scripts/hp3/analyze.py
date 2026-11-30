#!/usr/bin/env python3
"""Preregistered tests of HP level 3: does the free space of the arrangement tell the stealthy from the fluid that
matches it in every local descriptor measured (tlo, T6), and does that explain the piling gap left after block and the triplets (T6d)?

    analyze.py --level3 FILE --output FILE
    analyze.py --selftest

Unit: the arrangement. Descriptors (s_c, blockable, single; scripts/hp3/level3.py) of the bare arrangement; outcomes from its runs:
pile share at Phi = 0.01 and T_inf at Phi = 0.03 (as T5 and T6). Covariates per arrangement: block (scripts/local/descriptors.py;
data/local/descriptors.txt, T5 from data/hp2/block_t5.txt, T6 computed here with the same function) and
tri_share (scripts/t6/structure.py, computed here for every arrangement). Development: B1C stealthy and fluid, T3 sep, T4 lr20, lr5,
lr2.5, T5 blo and bhi, T6 tlo and thi (176 arrangements). Validation: B1 stealthy, fluid and perturbed at d' = 1.2, arr000-011.

  H3a (primary) stealthy - tlo for each descriptor, Welch, 95 % intervals Bonferroni-corrected for 3 descriptors (98.33 %). "Differs"
      if the interval excludes 0.
  H3b only for descriptors that differ in H3a. Per-arrangement OLS on development: pile ~ block + tri_share (M0) and
      pile ~ block + tri_share + descriptor (M1). Residual gap G = mean residual(stealthy) - mean residual(tlo), Welch 95 % interval.
      "Explains the gap" if |G1| <= |G0| / 2 and the interval of G1 contains 0; "does not" otherwise. The same for T_inf, reported.
  H3c for descriptors that explain the gap. M1 fitted on development predicts the B1 class means of the pile share. "Validated" if the
      error is at most 0.03 for stealthy and fluid and M1 errs no more than M0 in at least two of the three classes.
Always, descriptive: stealthy - blo and stealthy - fluid in each descriptor; class means of descriptors, covariates and outcomes.
"""
import argparse
import collections
import importlib.util
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
from hgpaths import DATA, RUNS  # noqa: E402
_spec = importlib.util.spec_from_file_location('hp2_analyze', ROOT / 'scripts' / 'hp2' / 'analyze.py')   # same name as this script
hp2 = importlib.util.module_from_spec(_spec)   # read_table, welch, ols, predict, t5_block
_spec.loader.exec_module(hp2)

DESC = ('s_c', 'blockable', 'single')
DEV = {('B1C', 'stealthy'), ('B1C', 'fluid'), ('T3', 'sep'), ('T4', 'lr20'), ('T4', 'lr5'), ('T4', 'lr2.5'), ('T5', 'blo'), ('T5', 'bhi'),
       ('T6', 'tlo'), ('T6', 'thi')}
VAL = {('B1', 'stealthy'), ('B1', 'fluid'), ('B1', 'perturbed')}
PHI_PILE, PHI_T = 0.01, 0.03
ALPHA = 0.05 / len(DESC)
TOL_VAL = 0.03
HP3_DATA = DATA / 'hp3'


def _t6_structure():
    spec = importlib.util.spec_from_file_location('t6_structure', ROOT / 'scripts' / 't6' / 'structure.py')
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def _tri(path):
    return _t6_structure().triplets(str(path))[1]


def _block(path):
    sys.path.insert(0, str(ROOT / 'scripts' / 'local'))
    import descriptors
    return descriptors.describe(path)['block']


def covariates():
    """{(set, cls, idx): (block, tri_share)}, cached in data/covariates.txt."""
    cache = HP3_DATA / 'covariates.txt'
    if cache.exists():
        return {(r['set'], r['cls'], int(r['idx'])): (r['block'], r['tri_share']) for r in hp2.read_table(cache)}
    sys.path.insert(0, str(ROOT / 'scripts' / 'hp3'))
    import level3
    arr = level3.arrangements()
    blk = {(r['set'], r['class'], int(r['idx'])): r['block'] for r in hp2.read_table(DATA / 'local/descriptors.txt')}
    for (cls, idx), b in hp2.t5_block().items():
        blk[('T5', cls, idx)] = b
    need = [a for a in arr if (a[0], a[1], a[2]) not in blk]
    with ProcessPoolExecutor(12) as ex:
        for a, b in zip(need, ex.map(_block, [a[3] for a in need])):
            blk[(a[0], a[1], a[2])] = b
        tri = dict(zip([(a[0], a[1], a[2]) for a in arr], ex.map(_tri, [a[3] for a in arr])))
    lines = ["# Covariates per arrangement at d' = 1.2: block (scripts/local/descriptors.py) and tri_share (scripts/t6/structure.py)",
             '# columns: set cls idx block tri_share']
    for k in sorted(tri):
        lines.append(f'{k[0]} {k[1]} {k[2]} {blk[k]:.6g} {tri[k]:.6g}')
    cache.write_text('\n'.join(lines) + '\n')
    return {k: (blk[k], tri[k]) for k in tri}


def outcomes():
    """{(set, cls, idx): {Phi: (T_inf, pile)}}: the local analysis (B1, B1C, T3, T4) and the T5 and T6 runs."""
    sys.path.insert(0, str(ROOT / 'scripts' / 'b1'))
    import flow
    out = collections.defaultdict(dict)
    for r in hp2.read_table(DATA / 'local/outcomes.txt'):
        out[(r['set'], r['class'], int(r['idx']))][round(r['Phi'], 3)] = (r['T_inf'], r['pile'])
    for st in ('t5', 't6'):
        for r in flow.load([str(RUNS / f'{st}_results/{st}/runs')], True):
            out[(st.upper(), r['cls'], r['idx'])][round(r['rate'], 3)] = (r['T_inf'], r.get('pile', math.nan))
    return out


def assemble(level3_rows, cov, outc):
    recs = []
    for r in level3_rows:
        key = (r['set'], r['class'], int(r['idx']))
        o = outc.get(key, {})
        if key not in cov or PHI_PILE not in o or PHI_T not in o:
            continue
        rec = dict(set=key[0], cls=key[1], idx=key[2], block=cov[key][0], tri=cov[key][1], pile=o[PHI_PILE][1], T_inf=o[PHI_T][0])
        rec.update({k: r[k] for k in DESC})
        recs.append(rec)
    return recs


def tests(recs, outcome='pile'):
    lines, verdicts = [], {}
    dev = [r for r in recs if (r['set'], r['cls']) in DEV and np.isfinite(r[outcome])]
    pick = lambda rs, st, c, k: [r[k] for r in rs if r['set'] == st and r['cls'] == c]  # noqa: E731
    differ = []
    for k in DESC:
        a, b = pick(dev, 'B1C', 'stealthy', k), pick(dev, 'T6', 'tlo', k)
        if len(a) < 3 or len(b) < 3 or not np.all(np.isfinite(a + b)):
            verdicts[f'H3a {k}'] = ('not computable', math.nan, math.nan, math.nan)
            continue
        m, lo, hi = hp2.welch(a, b, ALPHA)
        v = 'differs' if lo > 0 or hi < 0 else 'no difference shown'
        verdicts[f'H3a {k}'] = (v, m, lo, hi)
        if v == 'differs':
            differ.append(k)
    y = np.array([r[outcome] for r in dev])
    cov = [np.array([r['block'] for r in dev]), np.array([r['tri'] for r in dev])]
    is_s = np.array([r['set'] == 'B1C' and r['cls'] == 'stealthy' for r in dev])
    is_t = np.array([r['set'] == 'T6' and r['cls'] == 'tlo' for r in dev])
    beta0, res0 = hp2.ols(cov, y)
    g0 = hp2.welch(res0[is_s], res0[is_t])
    verdicts['H3b M0 gap'] = ('reference', *g0)
    explain = []
    for k in differ:
        beta1, res1 = hp2.ols(cov + [np.array([r[k] for r in dev])], y)
        g1 = hp2.welch(res1[is_s], res1[is_t])
        ok = abs(g1[0]) <= abs(g0[0]) / 2 and g1[1] <= 0 <= g1[2]
        verdicts[f'H3b {k}'] = ('explains the gap' if ok else 'does not explain the gap', *g1)
        if ok:
            explain.append((k, beta1))
    val = [r for r in recs if (r['set'], r['cls']) in VAL and np.isfinite(r[outcome])]
    for k, beta1 in explain:
        err0, err1 = {}, {}
        for c in ('stealthy', 'fluid', 'perturbed'):
            rs = [r for r in val if r['cls'] == c]
            obs = np.mean([r[outcome] for r in rs])
            xc = [np.array([r['block'] for r in rs]), np.array([r['tri'] for r in rs])]
            err0[c] = abs(np.mean(hp2.predict(beta0, xc)) - obs)
            err1[c] = abs(np.mean(hp2.predict(beta1, xc + [np.array([r[k] for r in rs])])) - obs)
        ok = err1['stealthy'] <= TOL_VAL and err1['fluid'] <= TOL_VAL and sum(err1[c] <= err0[c] for c in err1) >= 2
        verdicts[f'H3c {k}'] = ('validated' if ok else 'not validated', err1['stealthy'], err1['fluid'], err1['perturbed'])
        lines.append(f'# H3c {k}: |error| M0 ' + ' '.join(f'{c} {err0[c]:.3f}' for c in err0) + ' | M1 '
                     + ' '.join(f'{c} {err1[c]:.3f}' for c in err1))
    return verdicts, lines


def report(recs):
    out = [f'# HP level 3: {len(recs)} arrangements', '# preregistered tests (outcome: pile share at Phi = 0.01)']
    v, extra = tests(recs, 'pile')
    for k, (verdict, *nums) in v.items():
        out.append(f'{k}: {verdict}: ' + ' '.join(f'{x:+.4f}' for x in nums))
    out += extra
    out.append('# reported, not tested: the same with T_inf at Phi = 0.03')
    vt, _ = tests(recs, 'T_inf')
    for k, (verdict, *nums) in vt.items():
        if k.startswith('H3b'):
            out.append(f'T_inf {k}: {verdict}: ' + ' '.join(f'{x:+.4f}' for x in nums))
    out.append('# descriptive: stealthy - blo and stealthy - fluid (B1C), Welch 95 %')
    pick = lambda st, c, k: [r[k] for r in recs if r['set'] == st and r['cls'] == c]  # noqa: E731
    for k in DESC:
        b = hp2.welch(pick('B1C', 'stealthy', k), pick('T5', 'blo', k))
        f = hp2.welch(pick('B1C', 'stealthy', k), pick('B1C', 'fluid', k))
        out.append(f'{k}: stealthy-blo ' + ' '.join(f'{x:+.4f}' for x in b) + ' | stealthy-fluid ' + ' '.join(f'{x:+.4f}' for x in f))
    out.append('# descriptive: set class n | block tri | s_c blockable single | pile T_inf (means)')
    g = collections.defaultdict(list)
    for r in recs:
        g[(r['set'], r['cls'])].append(r)
    for (s, c), rs in sorted(g.items()):
        m = lambda k: np.nanmean([r[k] for r in rs])  # noqa: E731
        out.append(f'{s} {c} n {len(rs)} | {m("block"):.3f} {m("tri"):.3f} | {m("s_c"):.4f} {m("blockable"):.4f} {m("single"):.4f} | '
                   f'{m("pile"):.3f} {m("T_inf"):.3f}')
    return '\n'.join(out) + '\n'


def selftest():
    rng = np.random.default_rng(5)

    def synth(effect):
        recs = []
        for (s, c) in sorted(DEV | VAL):
            for i in range(16 if s != 'B1' else 12):
                blk = {'stealthy': 0.06, 'blo': 0.06, 'tlo': 0.06, 'thi': 0.07, 'bhi': 0.25, 'fluid': 0.16,
                       'perturbed': 0.3}.get(c, 0.1) + 0.01 * rng.standard_normal()
                tri = {'stealthy': 0.026, 'tlo': 0.03, 'blo': 0.074, 'thi': 0.16, 'fluid': 0.089}.get(c, 0.08) + 0.01 * rng.standard_normal()
                sc = 1.6 + (effect if c != 'stealthy' else 0.0) + 0.02 * rng.standard_normal()
                pile = 0.1 + 0.9 * blk + 0.7 * tri - 0.5 * (sc - 1.6) + 0.01 * rng.standard_normal()
                recs.append(dict(set=s, cls=c, idx=i, block=blk, tri=tri, s_c=sc, blockable=0.3 + 0.02 * rng.standard_normal(),
                                 single=0.1 + 0.01 * rng.standard_normal(), pile=pile, T_inf=0.9 - pile / 3))
        return recs
    v1, _ = tests(synth(-0.06))
    v0, _ = tests(synth(0.0))
    ok = (v1['H3a s_c'][0] == 'differs' and v1['H3b s_c'][0] == 'explains the gap' and v1['H3c s_c'][0] == 'validated'
          and v1['H3a blockable'][0] == 'no difference shown' and v0['H3a s_c'][0] == 'no difference shown' and 'H3b s_c' not in v0)
    print('selftest', 'passed' if ok else 'FAILED')
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--level3')
    ap.add_argument('--output')
    ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    if not a.level3:
        ap.error('--level3 is required')
    recs = assemble(hp2.read_table(a.level3), covariates(), outcomes())
    text = report(recs)
    if a.output:
        Path(a.output).write_text(text)
    print(text, end='')
    return 0


if __name__ == '__main__':
    sys.exit(main())
