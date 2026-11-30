#!/usr/bin/env python3
"""Test of scripts/compare_classes.py on synthetic per-arrangement tables with known parameters.

    test_compare_classes.py REPO_ROOT

Class A and B: M arrangements, n trajectories each; the value of arrangement m is
mu + b_m + e_m with b_m ~ N(0, sigma_b^2) (frozen disorder) and e_m ~ N(0, sigma_w^2 / n)
(trajectory noise, reported as its standard error). Checks the means, the difference and its
interval, the between-arrangement variances and their ratio, the minimum detectable effect
against its formula, a null comparison, and the rejection of shared arrangements.
"""
import math
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

root = Path(sys.argv[1]).resolve()
script = root / 'scripts' / 'compare_classes.py'
failures = 0


def expect(cond, what):
    global failures
    print(('ok    ' if cond else 'FAIL  ') + what)
    failures += not cond


def table(path, prefix, M, n, params, rng):
    """params: {(name, where): (mu, sigma_b, sigma_w)}"""
    with open(path, 'w') as f:
        f.write('# synthetic\n# columns: sha256_body n observable where value se\n')
        for m in range(M):
            sha = f'{prefix}{m:063x}'
            for (name, where), (mu, sb, sw) in params.items():
                se = sw / math.sqrt(n)
                f.write(f'{sha} {n} {name} {where} {mu + rng.normal(0, sb) + rng.normal(0, se)!r} {se!r}\n')


def run(*args):
    r = subprocess.run([sys.executable, str(script), *map(str, args)], capture_output=True, text=True)
    return r


def rows(text, section=0):
    blocks = text.split('\n\n')
    return [l.split() for l in blocks[section].splitlines() if l and not l.startswith('#')]


rng = np.random.default_rng(7)
M, n = 400, 1000
A = {('var_dx', '10'): (100.0, 5.0, 200.0), ('D_eff', '-'): (2.0, 0.3, 10.0)}
B = {('var_dx', '10'): (110.0, 2.5, 200.0), ('D_eff', '-'): (2.0, 0.3, 10.0)}
with tempfile.TemporaryDirectory() as tmp:
    tmp = Path(tmp)
    table(tmp / 'a.arr', 'a', M, n, A, rng)
    table(tmp / 'b.arr', 'b', M, n, B, rng)
    r = run(tmp / 'a.arr', tmp / 'b.arr', '--observables', 'var_dx@deepest,D_eff', '--bootstrap', '4000',
            '--mde', '--mde-M', '30', '--mde-n', '1000')
    expect(r.returncode == 0, 'runs on synthetic tables')
    res = {(x[0], x[1]): [float(v) for v in x[2:]] for x in rows(r.stdout, 0)}
    v = res[('var_dx', '10')]
    # columns after where: M_A M_B mean_A mean_B diff lo hi rel p vbA lo hi vbB lo hi ratio lo hi
    expect(abs(v[2] - 100) < 1.0 and abs(v[3] - 110) < 1.0, f'class means ({v[2]:.2f}, {v[3]:.2f})')
    expect(v[5] < 10 < v[6] and v[8] < 0.01, f'difference 10 inside [{v[5]:.2f}, {v[6]:.2f}], p = {v[8]}')
    expect(abs(v[9] / 25 - 1) < 0.2 and abs(v[12] / 6.25 - 1) < 0.25,
           f'between variances 25 and 6.25 recovered ({v[9]:.1f}, {v[12]:.2f})')
    expect(v[16] < 0.25 < v[17], f'ratio 0.25 inside [{v[16]:.3f}, {v[17]:.3f}]')
    d = res[('D_eff', '-')]
    expect(d[8] > 0.05 and d[5] < 0 < d[6], f'null difference not rejected (p = {d[8]})')

    m = {(x[0], x[1]): [float(v) for v in x[2:]] for x in rows(r.stdout, 1)}[('var_dx', '10')]
    sbA, sbB, swA, swB = m[2], m[3], m[4], m[5]
    want = 2.8015852 * math.sqrt((sbA**2 + sbB**2) / 30 + (swA**2 + swB**2) / (30 * 1000))
    expect(abs(m[6] / want - 1) < 1e-4, f'MDE of the difference follows its formula ({m[6]:.4f} vs {want:.4f})')

    # Monte Carlo power: true difference = the MDE at M = 30, n = 1000 -> about 80 % rejections.
    mde = m[6]
    hits, trials = 0, 300
    for t in range(trials):
        va = 100 + rng.normal(0, 5.0, 30) + rng.normal(0, 200 / math.sqrt(n), 30)
        vb = 100 + mde + rng.normal(0, 2.5, 30) + rng.normal(0, 200 / math.sqrt(n), 30)
        se = math.sqrt(va.var(ddof=1) / 30 + vb.var(ddof=1) / 30)
        hits += abs(vb.mean() - va.mean()) / se > 1.959964
    expect(0.7 < hits / trials < 0.9, f'power at the MDE ~ 0.8 ({hits / trials:.2f}, Monte Carlo)')

    table(tmp / 'c.arr', 'a', 20, n, A, rng)
    r = run(tmp / 'a.arr', tmp / 'c.arr')
    expect(r.returncode != 0 and 'in both tables' in r.stderr, 'shared arrangements rejected')
    table(tmp / 'd.arr', 'd', 3, n, A, rng)
    expect('# warning' in run(tmp / 'a.arr', tmp / 'd.arr', '--observables', 'D_eff').stdout,
           'warning with fewer than 10 arrangements')

sys.exit(1 if failures else 0)
