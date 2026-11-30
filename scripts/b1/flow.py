#!/usr/bin/env python3
"""Preregistered tests of stage B1 (monodisperse dense flow: trap blocking and clogging).

    flow.py --dense DIR [DIR ...] --dilute DIR [DIR ...] [--half dev|confirm|all] [--output FILE]
    flow.py --selftest

--dense, --dilute: directories holding the run directories of scripts/sweeps/b1_dense.toml and b1_dilute.toml
(each run directory has params.in, trajectories.dat and state.dat). Class, size d', arrangement index and feed
rate come from params.in (the obstacle file name <family>_rho0.2_arr<NNN>_d<size>.obs, and feed_rate). Halves:
isotropic arrangements by the parity of their index (even: dev, odd: confirm); the triangular lattice by the parity
of the seed index. Grains are ordered by id (= injection order).

  T       fraction of the fed grains that leave.
  T_inf   stationary transmission: fraction that leave among the last 40 % of the fed grains (ids >= 0.6 n).
  T_first fraction of the first 5 % of the fed grains that leave within 500 after their injection (the residence
          limit of the dilute reference, so that a grain held up and released later by others does not count).
  T_dil   dilute transmission of the same arrangement and size.

  B1a  Trap blocking: at d' = 1.4 and feed rate 0.01, for each of stealthy, fluid and perturbed, G = T_inf - T_dil
       paired by arrangement, mean and 95 % t interval over the arrangements of the half. Supported if the lower
       limit is above 0.10 in all three classes; refuted if the upper limit is below 0.03 in some class; else
       inconclusive.
  B1b  Clogging at high flux: at d' = 1.4, for each class, D = T_inf(0.1) - T_inf(0.01) paired by arrangement.
       Supported if the upper limit is below -0.05 in all three classes; refuted if the lower limit is above 0 in
       some class; else inconclusive.
  B1c  Class and blocking: at d' = 1.4 and feed rate 0.01, G(stealthy) - G(fluid), Welch 95 % interval. 'Differ' if
       the interval excludes 0; 'equal' if it lies within +-0.05; else inconclusive.
  B1d  Dilute limit of the first grains: at feed rate 0.003, T_first - T_dil over every (class, size, arrangement)
       of the isotropic classes, mean and 95 % t interval. Supported if the interval lies within +-0.05; refuted if
       it lies wholly outside; else inconclusive.
Always, descriptive: T, T_inf, T_first and G per (class, size, feed rate); the triangular lattice per (size, feed
rate); the decline R = T(last 20 %) - T(20-40 %) (a falling outflow within the run: clogging); the trapped grains per
unit area of the band and the share of them touching another trapped grain (piles).

--selftest builds synthetic runs and checks the verdicts.
"""
import argparse
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hg_trajectories import read_trajectories  # noqa: E402

FAMILY = {'stealthy-chi0.3': 'stealthy', 'fluid': 'fluid', 'perturbed-matchv': 'perturbed', 'lattice': 'tri', 'fluid-sep': 'sep',
          'stealthy-lr20': 'lr20', 'stealthy-lr5': 'lr5', 'stealthy-lr2.5': 'lr2.5',
          'fluid-blo': 'blo', 'fluid-bhi': 'bhi', 'fluid-tlo': 'tlo', 'fluid-thi': 'thi',
          'fluid-tnr': 'tnr'}
CLASSES = ['stealthy', 'fluid', 'perturbed']
D_TEST, F_TEST, F_HIGH, F_LOW = 1.4, 0.01, 0.1, 0.003


# ----------------------------------------------------------------------------- reading

def read_params(path):
    p = {}
    for line in Path(path).read_text().splitlines():
        m = re.match(r'^([A-Za-z_][A-Za-z0-9_]*)\s*:\s*(.*?)\s*(#.*)?$', line)
        if m:
            p[m[1]] = m[2]
    return p


def describe(params, run_name):
    """(class, d', arrangement index or seed index, feed rate or None) of a run."""
    stem = Path(params['obstacle_file']).stem
    m = re.fullmatch(r'(.+?)_rho[\d.]+_arr(\d+)_d([\d.]+)', stem)
    if not m or m[1] not in FAMILY:
        raise ValueError(f'{run_name}: unexpected obstacle file {stem}')
    cls, d = FAMILY[m[1]], float(m[3])
    idx = int(m[2])
    if cls == 'tri':
        idx = int(re.search(r'_seed(\d+)$', run_name)[1])
    rate = float(params['feed_rate']) if 'feed_rate' in params else None
    return cls, d, idx, rate


T_DILUTE_LIMIT = 500.0


def transmissions(cols):
    order = np.argsort(cols['id'])
    out = ~cols['trapped'][order]
    early = out & (np.nan_to_num(cols['t_exit'][order], nan=np.inf) < T_DILUTE_LIMIT)
    n = len(out)
    fifth = n // 5
    return dict(n=n, T=out.mean(), T_inf=out[int(0.6 * n):].mean(), T_first=early[:max(1, n // 20)].mean(),
                R=out[4 * fifth:].mean() - out[fifth:2 * fifth].mean())


def piles(state_path, band_area):
    """Trapped grains per unit area, and the share touching another trapped grain (no periodic image: edge effect)."""
    rows = [line.split() for line in Path(state_path).read_text().splitlines() if line and not line.startswith('#')]
    pts = np.array([(float(r[4]), float(r[5])) for r in rows if r[3] == '1'])
    if len(pts) < 2:
        return len(pts) / band_area, 0.0
    from scipy.spatial import cKDTree
    d, _ = cKDTree(pts).query(pts, k=2)
    return len(pts) / band_area, float(np.mean(d[:, 1] < 1.05))


def load(dirs, dense):
    runs = []
    for top in dirs:
        for rd in sorted(Path(top).glob('*/')):
            if not (rd / 'params.in').exists() or not (rd / 'trajectories.dat').exists():
                continue
            p = read_params(rd / 'params.in')
            cls, d, idx, rate = describe(p, rd.name)
            if dense != (p.get('mode') == 'dense'):
                raise ValueError(f'{rd}: mode {p.get("mode")} in the {"dense" if dense else "dilute"} set')
            h, cols = read_trajectories(rd / 'trajectories.dat')
            r = dict(cls=cls, d=d, idx=idx, rate=rate, **transmissions(cols))
            if dense and (rd / 'state.dat').exists() and (rd / 'log.out').exists():
                log = (rd / 'log.out').read_text()
                m_lx = re.search(r'_Lx([\d.]+)_', rd.name)   # the launcher puts Lx in the run name
                lx = float(m_lx[1]) if m_lx else math.nan
                band = re.search(r'obstacle band: y in \[([\d.eE+-]+), ([\d.eE+-]+)\)', log)
                area = lx * (float(band[2]) - float(band[1])) if band and lx == lx else math.nan
                r['density'], r['pile'] = piles(rd / 'state.dat', area)
            runs.append(r)
    return runs


def in_half(r, half):
    if half == 'all':
        return True
    return (r['idx'] % 2 == 0) == (half == 'dev')


# ----------------------------------------------------------------------------- statistics

def t_interval(x):
    x = np.asarray(x, float)
    n = len(x)
    if n < 2:
        return float(x.mean()) if n else math.nan, math.nan, math.nan
    m, se = x.mean(), x.std(ddof=1) / math.sqrt(n)
    q = stats.t.ppf(0.975, n - 1)
    return m, m - q * se, m + q * se


def welch_interval(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
    df = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1))
    q = stats.t.ppf(0.975, df)
    m = a.mean() - b.mean()
    return m, m - q * math.sqrt(va + vb), m + q * math.sqrt(va + vb)


def paired(dense, dilute, cls, d, rate, key='T_inf'):
    dil = {r['idx']: r['T'] for r in dilute if r['cls'] == cls and r['d'] == d}
    return {r['idx']: r[key] - dil[r['idx']] for r in dense
            if r['cls'] == cls and r['d'] == d and r['rate'] == rate and r['idx'] in dil}


def tests(dense, dilute):
    out = {}
    g = {c: paired(dense, dilute, c, D_TEST, F_TEST) for c in CLASSES}
    a = {c: t_interval(list(g[c].values())) for c in CLASSES}
    out['B1a'] = (a, 'supported' if all(v[1] > 0.10 for v in a.values()) else
                  'refuted' if any(v[2] < 0.03 for v in a.values()) else 'inconclusive')
    b = {}
    for c in CLASSES:
        lo = {r['idx']: r['T_inf'] for r in dense if r['cls'] == c and r['d'] == D_TEST and r['rate'] == F_TEST}
        hi = {r['idx']: r['T_inf'] for r in dense if r['cls'] == c and r['d'] == D_TEST and r['rate'] == F_HIGH}
        b[c] = t_interval([hi[i] - lo[i] for i in lo if i in hi])
    out['B1b'] = (b, 'supported' if all(v[2] < -0.05 for v in b.values()) else
                  'refuted' if any(v[1] > 0 for v in b.values()) else 'inconclusive')
    c = welch_interval(list(g['stealthy'].values()), list(g['fluid'].values()))
    out['B1c'] = (c, 'differ' if c[1] > 0 or c[2] < 0 else 'equal' if -0.05 <= c[1] and c[2] <= 0.05 else 'inconclusive')
    first = []
    for cl in CLASSES:
        for d in sorted({r['d'] for r in dense if r['cls'] == cl}):
            first += list(paired(dense, dilute, cl, d, F_LOW, 'T_first').values())
    e = t_interval(first)
    out['B1d'] = ((e, len(first)), 'supported' if -0.05 <= e[1] and e[2] <= 0.05 else
                  'refuted' if e[1] > 0.05 or e[2] < -0.05 else 'inconclusive')
    return out


def table(dense, dilute):
    lines = ['# class d rate n_runs T T_inf T_first T_dil G=T_inf-T_dil R density pile']
    dil = defaultdict(list)
    for r in dilute:
        dil[(r['cls'], r['d'])].append(r['T'])
    groups = defaultdict(list)
    for r in dense:
        groups[(r['cls'], r['d'], r['rate'])].append(r)
    for (cls, d, rate), rs in sorted(groups.items()):
        m = lambda k: np.nanmean([r.get(k, math.nan) for r in rs])  # noqa: E731
        td = np.mean(dil[(cls, d)]) if dil[(cls, d)] else math.nan
        lines.append(f'{cls} {d:g} {rate:g} {len(rs)} {m("T"):.3f} {m("T_inf"):.3f} {m("T_first"):.3f} {td:.3f} '
                     f'{m("T_inf") - td:.3f} {m("R"):+.3f} {m("density"):.4f} {m("pile"):.2f}')
    return lines


def report(dense, dilute, half):
    res = tests(dense, dilute)
    lines = [f'# B1, half {half}: {len(dense)} dense runs, {len(dilute)} dilute runs', '# preregistered tests']
    a, v = res['B1a']
    lines.append(f'B1a {v}: ' + '; '.join(f'{c} G = {m:.3f} [{lo:.3f}, {hi:.3f}]' for c, (m, lo, hi) in a.items()))
    b, v = res['B1b']
    lines.append(f'B1b {v}: ' + '; '.join(f'{c} D = {m:.3f} [{lo:.3f}, {hi:.3f}]' for c, (m, lo, hi) in b.items()))
    (m, lo, hi), v = res['B1c']
    lines.append(f'B1c {v}: G(stealthy) - G(fluid) = {m:.3f} [{lo:.3f}, {hi:.3f}]')
    ((m, lo, hi), n), v = res['B1d']
    lines.append(f'B1d {v}: T_first - T_dil = {m:.3f} [{lo:.3f}, {hi:.3f}] over {n} pairs')
    lines.append('# descriptive')
    lines += table(dense, dilute)
    return '\n'.join(lines) + '\n'


# ----------------------------------------------------------------------------- self test

def selftest():
    rng = np.random.default_rng(1)

    def synth(gain, drop, first_bias):
        dense, dilute = [], []
        for cls in CLASSES:
            for idx in range(12):
                for d in [1.0, 1.4]:
                    td = 0.1 + 0.01 * rng.standard_normal()
                    dilute.append(dict(cls=cls, d=d, idx=idx, rate=None, T=td))
                    for rate in [0.003, 0.01, 0.1]:
                        t = td + gain + (drop if rate == 0.1 else 0) + 0.02 * rng.standard_normal()
                        dense.append(dict(cls=cls, d=d, idx=idx, rate=rate, T=t, T_inf=t,
                                          T_first=td + first_bias + 0.03 * rng.standard_normal(), R=0.0))
        return dense, dilute

    ok = True
    res = tests(*synth(0.3, -0.2, 0.0))
    ok &= res['B1a'][1] == 'supported' and res['B1b'][1] == 'supported' and res['B1d'][1] == 'supported'
    ok &= res['B1c'][1] in ('equal', 'inconclusive')
    res = tests(*synth(0.0, 0.05, 0.2))
    ok &= res['B1a'][1] == 'refuted' and res['B1b'][1] == 'refuted' and res['B1d'][1] == 'refuted'
    print('selftest', 'passed' if ok else 'FAILED')
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--dense', nargs='+')
    ap.add_argument('--dilute', nargs='+')
    ap.add_argument('--half', choices=['dev', 'confirm', 'all'], default='dev')
    ap.add_argument('--output')
    ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    if not a.dense or not a.dilute:
        ap.error('--dense and --dilute are required')
    dense = [r for r in load(a.dense, True) if in_half(r, a.half)]
    dilute = [r for r in load(a.dilute, False) if in_half(r, a.half)]
    text = report(dense, dilute, a.half)
    if a.output:
        Path(a.output).write_text(text)
    print(text, end='')
    return 0


if __name__ == '__main__':
    sys.exit(main())
