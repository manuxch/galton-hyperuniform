#!/usr/bin/env python3
"""Which local property of the arrangement sets piles and transmission in dense flow at d' = 1.2?

    analyze.py [--data data/local] [--validate] [--output FILE]

Reads data/descriptors.txt (scripts/local/descriptors.py) and data/outcomes.txt (scripts/local/outcomes.py). Per arrangement, the
outcomes are the means over Phi = 0.01, 0.03, 0.1 of the pile share and of T_inf.

Development (exploratory; B1C, T3, T4: stealthy, fluid, sep, lr20, lr5, lr2.5, 112 arrangements): for every descriptor, the correlation
of the class means with the outcome, the pooled within-class correlation, both slopes, and how much of each class-minus-fluid difference
is left after a single linear fit on the descriptor (with the F test of the class terms added to it).

Validation (--validate; B1 arrangements arr000-arr011 of stealthy, fluid and perturbed, never used in the development; the perturbed
lattice is a class the development did not see). Fixed before looking at B1:
  model     the descriptor `block` (passages a trapped grain closes, per trap), with the line pile = a + b block and T = a' + b' block
            fitted on the 112 development arrangements;
  V1        the B1 class means of the pile share fall within the prediction +- 0.03 (the size of the residual class terms in the
            development) for the three classes;
  V2        the class differences stealthy - fluid and perturbed - fluid of the pile share have the sign and, within a factor 2, the size
            the model predicts;
  V3        the pooled within-class correlation of block with the pile share in B1 is positive, one-sided p < 0.05;
  V4        (T_inf, weaker: within-class reliability of T_inf is near 0) the B1 class means of T_inf are ordered as the model predicts.
"""
import argparse
import collections
import sys
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
from hgpaths import DATA  # noqa: E402
PHI = (0.01, 0.03, 0.1)
DEV = {'B1C', 'T3', 'T4'}


def load(data):
    desc, keys = {}, None
    for line in open(Path(data) / 'descriptors.txt'):
        if line.startswith('# columns'):
            keys = line.split()[5:]
        if line.startswith('#'):
            continue
        v = line.split()
        desc[(v[0], v[1], int(v[2]))] = dict(zip(keys, map(float, v[3:])))
    out = collections.defaultdict(dict)
    for line in open(Path(data) / 'outcomes.txt'):
        if line.startswith('#'):
            continue
        s, c, i, phi, _, ti, p = line.split()
        out[(s, c, int(i))][float(phi)] = (float(ti), float(p))
    return desc, keys, out


def table(desc, out, sets):
    rows = []
    for k, o in out.items():
        if k[0] in sets and k in desc and all(f in o for f in PHI):
            rows.append(dict(cls=k[1], **desc[k], pile=np.mean([o[f][1] for f in PHI]), T=np.mean([o[f][0] for f in PHI]),
                             p01=o[0.01][1], p10=o[0.1][1], T01=o[0.01][0], T10=o[0.1][0]))
    return rows


def demean(rows, key):
    mu = {c: np.mean([r[key] for r in rows if r['cls'] == c]) for c in {r['cls'] for r in rows}}
    return np.array([r[key] - mu[r['cls']] for r in rows])


def means(rows, key, classes):
    return np.array([np.mean([r[key] for r in rows if r['cls'] == c]) for c in classes])


def class_terms(rows, k, y):
    x = np.array([r[k] for r in rows])
    yy = np.array([r[y] for r in rows])
    cl = np.array([r['cls'] for r in rows])
    b, a = np.polyfit(x, yy, 1)
    res = yy - (a + b * x)
    terms = {c: (yy[cl == c].mean() - yy[cl == 'fluid'].mean(), res[cl == c].mean() - res[cl == 'fluid'].mean()) for c in sorted(set(cl))}
    X0 = np.column_stack([np.ones_like(x), x])
    cls = sorted(set(cl))
    X1 = np.column_stack([X0] + [(cl == c).astype(float) for c in cls[1:]])
    r0 = np.sum((yy - X0 @ np.linalg.lstsq(X0, yy, rcond=None)[0]) ** 2)
    r1 = np.sum((yy - X1 @ np.linalg.lstsq(X1, yy, rcond=None)[0]) ** 2)
    df1, df2 = X1.shape[1] - X0.shape[1], len(yy) - X1.shape[1]
    f = ((r0 - r1) / df1) / (r1 / df2)
    return terms, f, 1 - stats.f.cdf(f, df1, df2), (a, b)


def development(rows, keys):
    cl = sorted({r['cls'] for r in rows})
    lines = [f'# development (exploratory): {len(rows)} arrangements, classes {" ".join(cl)}']
    for a, b in (('p01', 'p10'), ('T01', 'T10')):
        lines.append(f'within-class reliability {a} vs {b}: r = {stats.pearsonr(demean(rows, a), demean(rows, b))[0]:+.2f}')
    for y in ('pile', 'T'):
        lines.append(f'# outcome {y}: class means ' + ' '.join(f'{c} {m:.3f}' for c, m in zip(cl, means(rows, y, cl))))
        lines.append('# descriptor | between-class r, slope | within-class r (p), slope | class minus fluid: raw -> after the descriptor | F (p) of the class terms')
        for k in keys:
            cm, ym = means(rows, k, cl), means(rows, y, cl)
            rw, pw = stats.pearsonr(demean(rows, k), demean(rows, y))
            terms, f, p, _ = class_terms(rows, k, y)
            lines.append(f'{y} {k}: {stats.pearsonr(cm, ym)[0]:+.2f} {np.polyfit(cm, ym, 1)[0]:+.3g} | {rw:+.2f} ({pw:.3f}) '
                         f'{np.polyfit(demean(rows, k), demean(rows, y), 1)[0]:+.3g} | '
                         + ' '.join(f'{c} {t[0]:+.3f}->{t[1]:+.3f}' for c, t in terms.items() if c != 'fluid') + f' | {f:.2f} ({p:.3f})')
    return lines


def validation(dev, val):
    cl = ['stealthy', 'fluid', 'perturbed']
    lines = [f'# validation (fixed before looking at B1): {len(val)} B1 arrangements; model fitted on the {len(dev)} development ones']
    res = {}
    for y in ('pile', 'T'):
        _, _, _, (a, b) = class_terms(dev, 'block', y)
        bm = means(val, 'block', cl)
        pred, obs = a + b * bm, means(val, y, cl)
        ci = [stats.t.interval(0.95, len([r for r in val if r['cls'] == c]) - 1, loc=np.mean([r[y] for r in val if r['cls'] == c]),
                               scale=stats.sem([r[y] for r in val if r['cls'] == c])) for c in cl]
        res[y] = (pred, obs)
        lines.append(f'{y}: model {a:+.4f} + {b:+.4f} block | ' + ' | '.join(
            f'{c} block {x:.3f} predicted {p:.3f} observed {o:.3f} [{lo:.3f}, {hi:.3f}]' for c, x, p, o, (lo, hi) in zip(cl, bm, pred, obs, ci)))
    pred, obs = res['pile']
    v1 = all(abs(p - o) < 0.03 for p, o in zip(pred, obs))
    dp, do = pred[[0, 2]] - pred[1], obs[[0, 2]] - obs[1]
    v2 = all(np.sign(p) == np.sign(o) and 0.5 <= o / p <= 2 for p, o in zip(dp, do))
    rw, pw = stats.pearsonr(demean(val, 'block'), demean(val, 'pile'))
    v3 = rw > 0 and pw / 2 < 0.05
    pt, ot = res['T']
    v4 = list(np.argsort(pt)) == list(np.argsort(ot))
    lines += [f'V1 {"passed" if v1 else "failed"}: |predicted - observed| pile per class: ' + ' '.join(f'{abs(p - o):.3f}' for p, o in zip(pred, obs)),
              f'V2 {"passed" if v2 else "failed"}: stealthy - fluid predicted {dp[0]:+.3f} observed {do[0]:+.3f}; perturbed - fluid predicted '
              f'{dp[1]:+.3f} observed {do[1]:+.3f}',
              f'V3 {"passed" if v3 else "failed"}: within-class r(block, pile) = {rw:+.2f}, one-sided p = {pw / 2:.4f}',
              f'V4 {"passed" if v4 else "failed"}: T_inf order predicted ' + ' '.join(np.array(cl)[np.argsort(pt)]) + ', observed '
              + ' '.join(np.array(cl)[np.argsort(ot)])]
    return lines


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--data', default=str(DATA / 'local'))
    ap.add_argument('--validate', action='store_true')
    ap.add_argument('--output')
    a = ap.parse_args()
    desc, keys, out = load(a.data)
    dev = table(desc, out, DEV)
    lines = development(dev, keys)
    if a.validate:
        lines += validation(dev, table(desc, out, {'B1'}))
    text = '\n'.join(lines) + '\n'
    if a.output:
        Path(a.output).write_text(text)
    print(text, end='')


if __name__ == '__main__':
    main()
