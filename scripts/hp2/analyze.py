#!/usr/bin/env python3
"""Preregistered tests of HP level 2: does the effective arrangement left by the trapped grains tell the stealthy from
the fluid with the stealthy's block (blo, T5), and does that explain the piling gap block leaves (T5c)?

    analyze.py --level2 FILE --output FILE
    analyze.py --selftest

Unit: the arrangement. Descriptors (wall, width, cells; scripts/hp2/level2.py) from its run at Phi = 0.1; outcomes from other runs of the
same arrangement: pile share at Phi = 0.01, T_inf at Phi = 0.03 (as T5). block per arrangement from scripts/local/descriptors.py
(data/local/descriptors.txt; T5 arrangements computed here, same function). Development: B1C stealthy and fluid, T3 sep,
T4 lr20, lr5, lr2.5, T5 blo and bhi. Validation: B1 stealthy, fluid and perturbed at d' = 1.2, arr000-011.

  H2a (primary) stealthy - blo for each descriptor, Welch, 95 % intervals Bonferroni-corrected for 3 descriptors (98.33 %). "Differs"
      if the interval excludes 0.
  H2b only for descriptors that differ in H2a. Per-arrangement OLS on development: pile ~ block (M0) and pile ~ block + descriptor (M1).
      Residual gap G = mean residual(stealthy) - mean residual(blo), with a Welch 95 % interval. "Explains the gap" if |G1| <= |G0| / 2
      and the interval of G1 contains 0; "does not" otherwise. The same for T_inf, reported, not tested.
  H2c for descriptors that explain the gap. M1 fitted on development predicts the B1 class means of the pile share. "Validated" if the
      error is at most 0.03 for stealthy and fluid and M1 errs no more than M0 in at least two of the three classes.
"""
import argparse
import collections
import math
import sys
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
from hgpaths import DATA, RUNS  # noqa: E402
DESC = ('wall', 'width', 'cells')
DEV = {('B1C', 'stealthy'), ('B1C', 'fluid'), ('T3', 'sep'), ('T4', 'lr20'), ('T4', 'lr5'), ('T4', 'lr2.5'), ('T5', 'blo'), ('T5', 'bhi')}
VAL = {('B1', 'stealthy'), ('B1', 'fluid'), ('B1', 'perturbed')}
SET_OF_DIR = {'b1_dense': 'B1', 'b1c': 'B1C', 't3': 'T3', 't4': 'T4', 't5': 'T5'}
PHI_DESC, PHI_PILE, PHI_T = 0.1, 0.01, 0.03
ALPHA = 0.05 / len(DESC)
TOL_VAL = 0.03


def read_table(path):
    rows, keys = [], None
    for line in open(path):
        if line.startswith('# columns:'):
            keys = line.split()[2:]
        elif line.strip() and not line.startswith('#'):
            r = {}
            for k, v in zip(keys, line.split()):
                try:
                    r[k] = float(v)
                except ValueError:
                    r[k] = v
            rows.append(r)
    return rows


def t5_outcomes():
    """{(class, idx, Phi): (T_inf, pile)} of the T5 runs (scripts/b1/flow.py, as scripts/local/outcomes.py)."""
    sys.path.insert(0, str(ROOT / 'scripts' / 'b1'))
    import flow
    out = {}
    for r in flow.load([str(RUNS / 't5_results/t5/runs')], True):
        out[(r['cls'], r['idx'], round(r['rate'], 3))] = (r['T_inf'], r.get('pile', math.nan))
    return out


def t5_block():
    """{(class, idx): block} of the T5 arrangements (reference units), with the function of scripts/local/descriptors.py."""
    cache = DATA / 'hp2/block_t5.txt'
    if cache.exists():
        return {(r['cls'], int(r['idx'])): r['block'] for r in read_table(cache)}
    sys.path.insert(0, str(ROOT / 'scripts' / 'local'))
    import descriptors
    lines = ['# block of the T5 arrangements at d\' = 1.2 (scripts/local/descriptors.py, describe)', '# columns: cls idx block']
    out = {}
    for arm in ('blo', 'bhi'):
        for f in sorted((RUNS / 'arrays/t5' / arm).glob('*.obs')):
            idx = int(f.stem.split('_arr')[1][:3])
            out[(arm, idx)] = descriptors.describe(f)['block']
            lines.append(f'{arm} {idx} {out[(arm, idx)]:.6g}')
    cache.write_text('\n'.join(lines) + '\n')
    return out


def assemble(level2_rows, outcome_rows, t5_out, block_rows, t5_blk):
    """One record per arrangement: set, cls, idx, descriptors (Phi = 0.1 run), block, pile (0.01), T_inf (0.03)."""
    desc = {}
    for r in level2_rows:
        st = SET_OF_DIR.get(r['set'], r['set'])
        if abs(r['rate'] - PHI_DESC) < 1e-9:
            desc[(st, r['cls'], int(r['idx']))] = r
    outc = collections.defaultdict(dict)
    for r in outcome_rows:
        outc[(r['set'], r['class'], int(r['idx']))][round(r['Phi'], 3)] = (r['T_inf'], r['pile'])
    for (cls, idx, phi), v in t5_out.items():
        outc[('T5', cls, idx)][phi] = v
    blk = {(r['set'], r['class'], int(r['idx'])): r['block'] for r in block_rows}
    for (cls, idx), b in t5_blk.items():
        blk[('T5', cls, idx)] = b
    recs = []
    for key, d in desc.items():
        o = outc.get(key, {})
        if key not in blk or PHI_PILE not in o or PHI_T not in o:
            continue
        rec = dict(set=key[0], cls=key[1], idx=key[2], block=blk[key], pile=o[PHI_PILE][1], T_inf=o[PHI_T][0])
        rec.update({k: d[k] for k in DESC})
        recs.append(rec)
    return recs


def welch(a, b, alpha=0.05):
    a, b = np.asarray(a, float), np.asarray(b, float)
    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
    se = math.sqrt(va + vb)
    df = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1))
    h = stats.t.ppf(1 - alpha / 2, df) * se
    m = a.mean() - b.mean()
    return m, m - h, m + h


def ols(X, y):
    X = np.column_stack([np.ones(len(y))] + list(X))
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    return beta, y - X @ beta


def predict(beta, X):
    return np.column_stack([np.ones(len(X[0]))] + list(X)) @ beta


def tests(recs, outcome='pile'):
    lines, verdicts = [], {}
    dev = [r for r in recs if (r['set'], r['cls']) in DEV and np.isfinite(r[outcome])]
    st = lambda rs, c, k: [r[k] for r in rs if r['set'] in ('B1C', 'T5') and r['cls'] == c]  # noqa: E731
    differ = []
    for k in DESC:
        a, b = st(dev, 'stealthy', k), st(dev, 'blo', k)
        if len(a) < 3 or len(b) < 3 or not np.all(np.isfinite(a + b)):
            verdicts[f'H2a {k}'] = ('not computable', math.nan, math.nan, math.nan)
            continue
        m, lo, hi = welch(a, b, ALPHA)
        v = 'differs' if lo > 0 or hi < 0 else 'no difference shown'
        verdicts[f'H2a {k}'] = (v, m, lo, hi)
        if v == 'differs':
            differ.append(k)
    y = np.array([r[outcome] for r in dev])
    blk = np.array([r['block'] for r in dev])
    is_s = np.array([r['set'] == 'B1C' and r['cls'] == 'stealthy' for r in dev])
    is_b = np.array([r['set'] == 'T5' and r['cls'] == 'blo' for r in dev])
    beta0, res0 = ols([blk], y)
    g0 = welch(res0[is_s], res0[is_b])
    verdicts['H2b M0 gap'] = ('reference', *g0)
    explain = []
    for k in differ:
        x = np.array([r[k] for r in dev])
        beta1, res1 = ols([blk, x], y)
        g1 = welch(res1[is_s], res1[is_b])
        ok = abs(g1[0]) <= abs(g0[0]) / 2 and g1[1] <= 0 <= g1[2]
        verdicts[f'H2b {k}'] = ('explains the gap' if ok else 'does not explain the gap', *g1)
        if ok:
            explain.append((k, beta1))
    val = [r for r in recs if (r['set'], r['cls']) in VAL and np.isfinite(r[outcome])]
    for k, beta1 in explain:
        err0, err1 = {}, {}
        for c in ('stealthy', 'fluid', 'perturbed'):
            rs = [r for r in val if r['cls'] == c]
            obs = np.mean([r[outcome] for r in rs])
            p0 = np.mean(predict(beta0, [np.array([r['block'] for r in rs])]))
            p1 = np.mean(predict(beta1, [np.array([r['block'] for r in rs]), np.array([r[k] for r in rs])]))
            err0[c], err1[c] = abs(p0 - obs), abs(p1 - obs)
        ok = err1['stealthy'] <= TOL_VAL and err1['fluid'] <= TOL_VAL and sum(err1[c] <= err0[c] for c in err1) >= 2
        verdicts[f'H2c {k}'] = ('validated' if ok else 'not validated', err1['stealthy'], err1['fluid'], err1['perturbed'])
        lines.append(f'# H2c {k}: |error| M0 ' + ' '.join(f'{c} {err0[c]:.3f}' for c in err0) + ' | M1 '
                     + ' '.join(f'{c} {err1[c]:.3f}' for c in err1))
    return verdicts, lines


def report(recs):
    out = [f'# HP level 2: {len(recs)} arrangements', '# preregistered tests (outcome: pile share at Phi = 0.01)']
    v, extra = tests(recs, 'pile')
    for k, (verdict, *nums) in v.items():
        out.append(f'{k}: {verdict}: ' + ' '.join(f'{x:+.4f}' for x in nums))
    out += extra
    out.append('# reported, not tested: the same with T_inf at Phi = 0.03')
    vt, _ = tests(recs, 'T_inf')
    for k, (verdict, *nums) in vt.items():
        if k.startswith('H2b'):
            out.append(f'T_inf {k}: {verdict}: ' + ' '.join(f'{x:+.4f}' for x in nums))
    out.append('# descriptive: set class n | block | wall width cells | pile T_inf (means)')
    g = collections.defaultdict(list)
    for r in recs:
        g[(r['set'], r['cls'])].append(r)
    for (s, c), rs in sorted(g.items()):
        m = lambda k: np.nanmean([r[k] for r in rs])  # noqa: E731
        out.append(f'{s} {c} n {len(rs)} | {m("block"):.3f} | {m("wall"):.3f} {m("width"):.3f} {m("cells"):.4f} | '
                   f'{m("pile"):.3f} {m("T_inf"):.3f}')
    return '\n'.join(out) + '\n'


def selftest():
    rng = np.random.default_rng(3)

    def synth(effect):
        recs = []
        for (s, c) in sorted(DEV | VAL):
            for i in range(16 if s != 'B1' else 12):
                blk = {'stealthy': 0.06, 'blo': 0.06, 'bhi': 0.25, 'fluid': 0.16, 'perturbed': 0.3}.get(c, 0.1) + 0.01 * rng.standard_normal()
                w = 2.0 + (effect if c != 'stealthy' else 0.0) + 0.05 * rng.standard_normal()
                pile = 0.1 + 1.0 * blk + 0.5 * (w - 2.0) + 0.01 * rng.standard_normal()
                recs.append(dict(set=s, cls=c, idx=i, block=blk, wall=w, width=1.2 + 0.05 * rng.standard_normal(),
                                 cells=0.01 * rng.standard_normal(), pile=pile, T_inf=0.9 - pile / 3))
        return recs
    v1, _ = tests(synth(0.1))
    v0, _ = tests(synth(0.0))
    ok = (v1['H2a wall'][0] == 'differs' and v1['H2b wall'][0] == 'explains the gap' and v1['H2c wall'][0] == 'validated'
          and v1['H2a width'][0] == 'no difference shown' and v0['H2a wall'][0] == 'no difference shown' and 'H2b wall' not in v0)
    print('selftest', 'passed' if ok else 'FAILED')
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--level2')
    ap.add_argument('--output')
    ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    if not a.level2:
        ap.error('--level2 is required')
    recs = assemble(read_table(a.level2), read_table(DATA / 'local/outcomes.txt'), t5_outcomes(),
                    read_table(DATA / 'local/descriptors.txt'), t5_block())
    text = report(recs)
    if a.output:
        Path(a.output).write_text(text)
    print(text, end='')
    return 0


if __name__ == '__main__':
    sys.exit(main())
