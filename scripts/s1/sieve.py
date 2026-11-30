#!/usr/bin/env python3
"""Preregistered tests of stage S1 (size sieve).

    sieve.py --runs DIR [DIR ...] --arrays ARRAYS_DIR [--half dev|confirm|all] [--output FILE]
    sieve.py --selftest

--runs: directories of the runs of scripts/sweeps/s1.toml (each run directory has trajectories.dat);
--arrays: runs/arrays/s1 (the rescaled files, which give the original arrangement of each run through
`rescaled_from`). The size d' is in the label of the run (<kind>.d<size>) and lengths are converted to
physical units (dx * d'). Halves: isotropic classes and the triangular lattice are split by the parity of the
first hex digit of the original arrangement's sha256_body (even: dev, odd: confirm), the DLD lattices, which
have one arrangement each, by the parity of the simulator seed. T = fraction of grains that leave.

  S1a  Deterministic lateral displacement separates sizes. For each shift epsilon and each pair of sizes with
       T >= 0.95, d' = |difference of mean dx| / pooled sd (pooled over the runs of the half). The (epsilon,
       pair) with the largest d' on the 'dev' half is evaluated on 'confirm' with a 95 % bootstrap interval
       over runs. Supported if the point value >= 1.5 and the lower limit >= 1.0; refuted if the point value
       < 0.5; else inconclusive.
  S1b  No drift without shifted rows. For the stealthy, fluid, perturbed and triangular classes at each size,
       the mean dx over the runs divided by the sd of dx, with its 95 % interval (t, over arrangements or
       seeds). Supported if every interval lies within +-0.1; refuted if some interval lies wholly outside it;
       else inconclusive.
  S1c  Stealthy and its matched fluid spread alike. Ratio of the sd of dx (geometric mean over arrangements)
       at each size, with the 95 % interval of a Welch test on the log. Supported if every interval lies within
       [0.9, 1.1]; refuted if some lies wholly outside it; else inconclusive.
Always, descriptive: T and the mean and sd of dx per (class, size), and the largest d' between sizes for every
class (the sieve of each array).

--selftest builds synthetic runs with and without a size-dependent drift and checks the verdicts.
"""
import argparse
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hg_trajectories import read_trajectories  # noqa: E402

T_MIN = 0.95
LAT_KINDS = ['eps0.1', 'eps0.15', 'eps0.2', 'eps0.25', 'eps0.3', 'eps0.4']
ISO = ['stealthy', 'fluid', 'perturbed', 'tri']


# ----------------------------------------------------------------------------- reading

def parse_name(name):
    """<class>[-<label>]_rho..._arr..._seed<k> -> (kind, size)."""
    head = name.split('_rho')[0]
    cls, _, label = head.partition('-')
    m = re.fullmatch(r'(?:(eps[\d.]+?|tri)\.)?d([\d.]+)', label)
    if cls == 'lattice':
        if not m or not m[1]:
            raise ValueError(f'{name}: lattice run without a kind in its label')
        return m[1], float(m[2])
    if not m or m[1]:
        raise ValueError(f'{name}: unexpected label')
    return cls, float(m[2])


def original_sha(arrays):
    out = {}
    for f in Path(arrays).rglob('*.obs'):
        sha = src = None
        for line in open(f):
            if not line.startswith('#'):
                break
            if line.startswith('# sha256_body:'):
                sha = line.split(':', 1)[1].strip()
            elif line.startswith('# rescaled_from:'):
                src = line.split(':', 1)[1].strip()
        if sha and src:
            out[sha] = src
    return out


def load(args):
    orig = original_sha(args.arrays)
    runs = []
    for d in args.runs:
        for tf in sorted(Path(d).glob('*/trajectories.dat')):
            kind, size = parse_name(tf.parent.name)
            head, cols = read_trajectories(tf)
            sha = head.get('obstacle_sha256_body', '')
            o = orig.get(sha)
            if o is None:
                continue
            ok = ~cols['trapped']
            lattice = kind.startswith('eps')
            half = int(head['seed']) % 2 if lattice else int(o[0], 16) % 2
            runs.append(dict(kind=kind, size=size, half=half, arr=o, n=len(ok), dx=cols['dx'][ok] * size,
                             d=size))
    return runs


# ----------------------------------------------------------------------------- statistics

def pooled(runs):
    dx = np.concatenate([r['dx'] for r in runs])
    return dx.mean(), dx.std(ddof=1), len(dx)


def dprime(a, b):
    ma, sa, _ = pooled(a)
    mb, sb, _ = pooled(b)
    return abs(mb - ma) / math.sqrt(0.5 * (sa ** 2 + sb ** 2))


def boot_dprime(a, b, rng, reps=1000):
    out = np.empty(reps)
    for i in range(reps):
        ra = [a[j] for j in rng.integers(0, len(a), len(a))]
        rb = [b[j] for j in rng.integers(0, len(b), len(b))]
        out[i] = dprime(ra, rb)
    return np.quantile(out, [0.025, 0.975])


def t_interval(x):
    x = np.asarray(x, float)
    n = len(x)
    m = x.mean()
    se = x.std(ddof=1) / math.sqrt(n)
    t = 2.0 if n > 30 else {2: 12.7, 3: 4.3, 4: 3.18, 5: 2.78, 6: 2.57, 7: 2.45, 8: 2.36, 9: 2.31, 10: 2.26,
                            11: 2.23, 12: 2.2, 13: 2.18, 14: 2.16, 15: 2.14, 16: 2.13, 17: 2.12, 18: 2.11,
                            19: 2.1, 20: 2.09}.get(n, 2.05) if n <= 20 else 2.05
    return m, m - t * se, m + t * se


def group_by(runs, key):
    g = defaultdict(list)
    for r in runs:
        g[key(r)].append(r)
    return g


def analyse(runs, dev_runs=None, rng=None):
    """runs: the half under test. dev_runs: the dev half, to pick the (epsilon, pair) of S1a."""
    rng = rng or np.random.default_rng(1729)
    dev_runs = runs if dev_runs is None else dev_runs
    out = {}
    cells = group_by(runs, lambda r: (r['kind'], r['size']))
    out['cells'] = {k: dict(T=sum(len(r['dx']) for r in v) / sum(r['n'] for r in v), mean=pooled(v)[0], sd=pooled(v)[1],
                            runs=len(v)) for k, v in sorted(cells.items())}
    # ---- S1a
    def pairs(rs, kind):
        c = group_by([r for r in rs if r['kind'] == kind], lambda r: r['size'])
        ok = {s: v for s, v in c.items() if sum(len(r['dx']) for r in v) / sum(r['n'] for r in v) >= T_MIN}
        sz = sorted(ok)
        return ok, [(sz[i], sz[j]) for i in range(len(sz)) for j in range(i + 1, len(sz))]
    best = None
    for kind in LAT_KINDS:
        ok, prs = pairs(dev_runs, kind)
        for p in prs:
            d = dprime(ok[p[0]], ok[p[1]])
            if best is None or d > best[0]:
                best = (d, kind, p)
    s1a = dict(verdict='inconclusive')
    if best:
        _, kind, (si, sj) = best
        ok, _ = pairs(runs, kind)
        if si in ok and sj in ok:
            d = dprime(ok[si], ok[sj])
            lo, hi = boot_dprime(ok[si], ok[sj], rng)
            s1a = dict(kind=kind, sizes=(si, sj), dev_d=best[0], d=d, lo=lo, hi=hi,
                       verdict='supported' if d >= 1.5 and lo >= 1.0 else 'refuted' if d < 0.5 else 'inconclusive')
    out['s1a'] = s1a
    sieve = {}
    for kind in LAT_KINDS + ISO:
        ok, prs = pairs(runs, kind)
        if prs:
            sieve[kind] = max((dprime(ok[a], ok[b]), a, b) for a, b in prs)
    out['sieve'] = sieve
    # ---- S1b
    rows, verdicts = {}, []
    for kind in ISO:
        for size in sorted({r['size'] for r in runs if r['kind'] == kind}):
            rs = [r for r in runs if r['kind'] == kind and r['size'] == size]
            units = group_by(rs, lambda r: r['arr'] if kind != 'tri' else id(r))
            means = [np.concatenate([r['dx'] for r in v]).mean() for v in units.values()]
            sd = pooled(rs)[1]
            if len(means) < 3:
                continue
            m, lo, hi = t_interval(means)
            rows[(kind, size)] = (m / sd, lo / sd, hi / sd)
            verdicts.append('in' if -0.1 <= lo / sd and hi / sd <= 0.1 else 'out' if lo / sd > 0.1 or hi / sd < -0.1 else 'mixed')
    out['s1b'] = dict(rows=rows, verdict='supported' if verdicts and all(v == 'in' for v in verdicts)
                      else 'refuted' if 'out' in verdicts else 'inconclusive')
    # ---- S1c
    rows, verdicts = {}, []
    for size in sorted({r['size'] for r in runs if r['kind'] == 'stealthy'}):
        sds = {}
        for kind in ('stealthy', 'fluid'):
            g = group_by([r for r in runs if r['kind'] == kind and r['size'] == size], lambda r: r['arr'])
            sds[kind] = np.array([math.log(np.concatenate([r['dx'] for r in v]).std(ddof=1)) for v in g.values()])
        a, b = sds['stealthy'], sds['fluid']
        if len(a) < 3 or len(b) < 3:
            continue
        d = a.mean() - b.mean()
        se = math.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b))
        lo, hi = math.exp(d - 2.0 * se), math.exp(d + 2.0 * se)
        rows[size] = (math.exp(d), lo, hi)
        verdicts.append('in' if lo >= 0.9 and hi <= 1.1 else 'out' if lo > 1.1 or hi < 0.9 else 'mixed')
    out['s1c'] = dict(rows=rows, verdict='supported' if verdicts and all(v == 'in' for v in verdicts)
                      else 'refuted' if 'out' in verdicts else 'inconclusive')
    return out


def report(res, title):
    L = [f'# {title}']
    a = res['s1a']
    if 'd' in a:
        L.append(f'S1a best (epsilon, sizes) on dev: {a["kind"]} {a["sizes"][0]:g} vs {a["sizes"][1]:g} (dev d\' {a["dev_d"]:.2f}); '
                 f'on this half d\' {a["d"]:.2f} [{a["lo"]:.2f}, {a["hi"]:.2f}] -> {a["verdict"]}')
    else:
        L.append(f'S1a -> {a["verdict"]} (no pair of sizes with T >= {T_MIN})')
    L.append("sieve: largest d' between two sizes, per class: " + '; '.join(f'{k} {v[0]:.2f} ({v[1]:g} vs {v[2]:g})' for k, v in res['sieve'].items()))
    b = res['s1b']
    L.append(f'S1b mean dx / sd (95 % interval), per class and size -> {b["verdict"]}')
    for (k, s), (m, lo, hi) in b['rows'].items():
        L.append(f'    {k:<10} d\'={s:<4g} {m:+.3f} [{lo:+.3f}, {hi:+.3f}]')
    c = res['s1c']
    L.append(f'S1c sd ratio stealthy/fluid, per size -> {c["verdict"]}')
    for s, (r, lo, hi) in c['rows'].items():
        L.append(f'    d\'={s:<4g} {r:.3f} [{lo:.3f}, {hi:.3f}]')
    L.append('cells (kind, size): T, mean dx, sd dx, runs')
    for (k, s), v in res['cells'].items():
        L.append(f'    {k:<10} {s:<4g} T={v["T"]:.3f} mean={v["mean"]:+.2f} sd={v["sd"]:.2f} runs={v["runs"]}')
    return '\n'.join(L) + '\n'


# ----------------------------------------------------------------------------- self test

def synthetic(seed, drift):
    """Runs shaped like the real ones: `drift` is the extra mean dx of the largest size in epsilon = 0.25."""
    rng = np.random.default_rng(seed)
    runs = []
    for size in (0.6, 1.2, 1.7):
        for kind in LAT_KINDS + ['tri']:
            for k in range(20):
                m = (-drift if (kind == 'eps0.25' and size == 1.7) else 0.0)
                runs.append(dict(kind=kind, size=size, half=k % 2, arr=kind, n=500,
                                 dx=rng.normal(m, 12.0 / (1 + 0.4 * size), 500), d=size))
        for kind in ('stealthy', 'fluid', 'perturbed'):
            for a in range(20):
                runs.append(dict(kind=kind, size=size, half=a % 2, arr=f'{kind}{a}', n=500,
                                 dx=rng.normal(0.0, 12.0 / (1 + 0.4 * size), 500), d=size))
    return runs


def selftest():
    ok = True

    def check(c, what):
        nonlocal ok
        print(('  ok   ' if c else '  FAIL ') + what)
        ok = ok and c
    for drift, want in ((14.0, 'supported'), (0.0, 'refuted')):
        runs = synthetic(5, drift)
        dev = [r for r in runs if r['half'] == 0]
        conf = [r for r in runs if r['half'] == 1]
        res = analyse(conf, dev)
        print(report(res, f'selftest drift={drift}').splitlines()[1])
        check(res['s1a']['verdict'] == want, f'drift {drift}: S1a {want}')
        if drift == 0.0:
            check(res['s1b']['verdict'] == 'supported', 'no drift: S1b supported')
            check(res['s1c']['verdict'] == 'supported', 'same spread: S1c supported')
    # isotropic class with a drift: S1b refuted; with a different spread: S1c refuted
    runs = synthetic(6, 0.0)
    for r in runs:
        if r['kind'] == 'stealthy':
            r['dx'] = r['dx'] * 1.3 + 3.0
    res = analyse([r for r in runs if r['half'] == 1], [r for r in runs if r['half'] == 0])
    check(res['s1b']['verdict'] == 'refuted', 'a drift in the stealthy class: S1b refuted')
    check(res['s1c']['verdict'] == 'refuted', 'a wider stealthy class: S1c refuted')
    check(parse_name('lattice-eps0.25.d1.2_rho0.288_Lx266.3_arrabcd_seed3') == ('eps0.25', 1.2), 'run name: DLD')
    check(parse_name('stealthy-d0.6_rho0.5_Lx1_arr1_seed1') == ('stealthy', 0.6), 'run name: isotropic')
    check(parse_name('lattice-tri.d1_rho0.2_Lx1_arr1_seed1') == ('tri', 1.0), 'run name: triangular')
    print('selftest ok' if ok else 'selftest FAILED')
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--runs', nargs='+')
    ap.add_argument('--arrays')
    ap.add_argument('--half', default='all', choices=['dev', 'confirm', 'all'])
    ap.add_argument('--output')
    ap.add_argument('--selftest', action='store_true')
    args = ap.parse_args()
    if args.selftest:
        sys.exit(selftest())
    runs = load(args)
    dev = [r for r in runs if r['half'] == 0]
    sel = runs if args.half == 'all' else dev if args.half == 'dev' else [r for r in runs if r['half'] == 1]
    res = analyse(sel, dev if args.half != 'all' else None)
    text = report(res, f'sieve.py half={args.half}: {len(sel)} runs')
    if args.output:
        Path(args.output).write_text(text)
    sys.stdout.write(text)


if __name__ == '__main__':
    main()
