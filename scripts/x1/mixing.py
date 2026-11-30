#!/usr/bin/env python3
"""Stage X1: mixing of two sources by superposition of the dilute propagators of T1. No new runs.

    mixing.py [--t1 runs/t1_traj/t1/runs] [--pilot runs/pilot_traj/pilot/runs] [--output data/x1/mixing.txt]
    mixing.py --selftest

In the dilute limit grains do not interact, so a mixture of two species released from two point sources is the superposition of their
propagators: species A from x = 0, species B from x = Delta, both with the propagator P(dx; y) of the arrangement (the same grains: the
species are equal; only the source differs). From the 2000 trajectories of each arrangement (two seeds, T1 and the pilot that T1
reuses; 9 families x 2 densities x 30 arrangements), with the lateral displacement dx recorded at depths y = 5, 10, ..., 70 below the top
of the band (grains trapped above y do not count):
  p(x; y)  the propagator, a Gaussian kernel density of dx with bandwidth 1 d on a grid of 0.25 d;
  I(y)     the Danckwerts intensity of segregation of the mixture, I = 4 int (c - 1/2)^2 (p(x) + p(x - Delta)) / 2 dx with
           c = p(x) / (p(x) + p(x - Delta)): 1 fully segregated, 0 fully mixed; the Lacey index in the limit of many grains is 1 - I;
  y_m      mixing length: the depth at which I falls to 0.1, linear interpolation of ln I between sampled depths (censored above 70);
  I_G(y)   the same intensity for a Gaussian propagator with the variance of dx at that depth (plus the kernel variance H^2).
Separations Delta = 2 a and 4 a (a the mean spacing of the density).

Fixed before computing any mixing index (committed first, 17/11/2026), on the primary statistic I35 = I(y = 35 d; Delta = 2 a), Welch 95 %
intervals over the arrangements:
  X1a  stealthy chi = 0.3 against its matched fluid, at each density: "equal" if the interval of the difference lies within +-10 % of the
       fluid mean; "different" if it excludes 0 and is not within that band; else inconclusive. (Plan: equal D_eff, so equal mixing.)
  X1b  the triangular lattice against each disordered family, at each density: the lattice is "distinguished" if the interval excludes 0.
       (Plan: mixing tells the lattice from the disordered families.)
  X1c  is the variance enough? Per arrangement, r = I35 / I_G35; "Gaussian suffices" for a family and density if the mean of r is within
       +-10 % of 1 (t interval inside [0.9, 1.1]); else "shape matters" if the interval excludes 1, inconclusive otherwise.
Always, descriptive: I(y) per family, y_m for both separations, and the between-arrangement spread of y_m.
"""
import argparse
import collections
import glob
import math
import re
import sys
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
from hgpaths import DATA, RUNS  # noqa: E402
sys.path.insert(0, str(ROOT / 'scripts'))
sys.path.insert(0, str(ROOT / 'scripts' / 'b1'))
from hg_trajectories import read_trajectories  # noqa: E402
import flow  # noqa: E402

DEPTHS = list(range(5, 75, 5))
H, STEP, I_STAR, Y_PRIMARY = 1.0, 0.25, 0.1, 35
SEPARATIONS = (2, 4)
FAMILY = {'stealthy': 'stealthy-chi0.3', 'fluid': 'fluid', 'perturbed': 'perturbed-matchv'}


def kde(x, grid):
    """Gaussian kernel density of the samples x on grid (bandwidth H), normalised to 1."""
    if len(x) < 10:
        return None
    # histogram on the grid, then convolution with the kernel: exact enough at STEP << H
    edges = np.concatenate([grid - STEP / 2, [grid[-1] + STEP / 2]])
    h, _ = np.histogram(x, edges)
    k = np.arange(-int(4 * H / STEP), int(4 * H / STEP) + 1) * STEP
    w = np.exp(-0.5 * (k / H) ** 2)
    p = np.convolve(h, w / w.sum(), mode='same').astype(float)
    return p / (p.sum() * STEP)


def intensity(p, shift):
    """Danckwerts intensity for p at 0 and p shifted by `shift` grid steps."""
    q = np.zeros_like(p)
    q[shift:] = p[:-shift]
    tot = p + q
    m = tot > 1e-12
    c = np.where(m, p / np.where(m, tot, 1), 0.5)
    return 4 * np.sum((c - 0.5) ** 2 * tot / 2) * STEP


def gaussian_intensity(sigma, delta, grid):
    p = np.exp(-0.5 * (grid / sigma) ** 2)
    p /= p.sum() * STEP
    return intensity(p, int(round(delta / STEP)))


def mixing_length(ys, i_vals):
    for k in range(1, len(ys)):
        a, b = i_vals[k - 1], i_vals[k]
        if np.isfinite(a) and np.isfinite(b) and a > I_STAR >= b:
            la, lb = math.log(a), math.log(max(b, 1e-12))
            return ys[k - 1] + (math.log(I_STAR) - la) / (lb - la) * (ys[k] - ys[k - 1])
    return math.inf if np.all(np.asarray(i_vals)[np.isfinite(i_vals)] > I_STAR) else math.nan


def family_of(name):
    m = re.match(r'(.+?)_rho([\d.]+)_', name)
    fam = m[1]
    return {v: k for k, v in FAMILY.items()}.get(fam, fam), m[2]


def load(dirs):
    """{(family, rho, arrangement): {depth: array of dx}} pooling the seeds of each arrangement."""
    data = collections.defaultdict(lambda: collections.defaultdict(list))
    for top in dirs:
        for rd in sorted(Path(top).glob('*/')):
            if not (rd / 'trajectories.dat').exists():
                continue
            p = flow.read_params(rd / 'params.in')
            fam, rho = family_of(rd.name)
            arr = Path(p['obstacle_file']).stem
            if fam == 'lattice':
                # Deviation from the nominal design: the lattice has one arrangement run with 60 seeds; its replicates are pairs of
                # seeds (2000 grains, as one disordered arrangement), 30 per density.
                arr += f'_pair{int(re.search(r"_seed(\d+)$", rd.name.rstrip("/"))[1]) // 2}'
            _, cols = read_trajectories(rd / 'trajectories.dat')
            for y in DEPTHS:
                v = cols[f'dx_at_{y}']
                data[(fam, rho, arr)][y].append(v[np.isfinite(v)])
    return {k: {y: np.concatenate(v[y]) for y in DEPTHS} for k, v in data.items()}


def measure(data):
    grid = np.arange(-150, 150 + STEP / 2, STEP)
    out = {}
    for (fam, rho, arr), dd in data.items():
        a = float(rho) ** -0.5
        rec = {}
        for s in SEPARATIONS:
            shift = int(round(s * a / STEP))
            iv, ig = [], []
            for y in DEPTHS:
                p = kde(dd[y], grid)
                iv.append(intensity(p, shift) if p is not None else math.nan)
                ig.append(gaussian_intensity(math.hypot(dd[y].std(), H), s * a, grid) if len(dd[y]) > 10 else math.nan)
            rec[s] = dict(I=np.array(iv), IG=np.array(ig), ym=mixing_length(DEPTHS, iv), ymG=mixing_length(DEPTHS, ig))
        rec['n35'] = len(dd[Y_PRIMARY])
        rec['sd35'] = dd[Y_PRIMARY].std()
        out[(fam, rho, arr)] = rec
    return out


def report(res):
    k35 = DEPTHS.index(Y_PRIMARY)
    groups = collections.defaultdict(list)
    for (fam, rho, _), r in res.items():
        groups[(fam, rho)].append(r)
    i35 = lambda fam, rho: [r[2]['I'][k35] for r in groups[(fam, rho)]]  # noqa: E731
    lines = ['# X1: mixing of two sources by superposition, dilute propagators of T1 (9 families x 2 densities)',
             f'# primary statistic I35 = I(y = {Y_PRIMARY} d; Delta = 2 a); Welch / t 95 % intervals over the arrangements', '# tests']
    for rho in ('0.1', '0.2'):
        st, fl = i35('stealthy', rho), i35('fluid', rho)
        d = flow.welch_interval(st, fl)
        band = 0.1 * np.mean(fl)
        v = 'equal' if (d[1] > -band and d[2] < band) else 'different' if (d[1] > 0 or d[2] < 0) else 'inconclusive'
        lines.append(f'X1a rho {rho} {v}: I35 stealthy - fluid {d[0]:+.4f} [{d[1]:+.4f}, {d[2]:+.4f}], band +-{band:.4f}')
    for rho in ('0.1', '0.2'):
        lat = i35('lattice', rho)
        for fam in sorted(f for f, r in groups if r == rho and f != 'lattice'):
            d = flow.welch_interval(lat, i35(fam, rho))
            v = 'distinguished' if (d[1] > 0 or d[2] < 0) else 'not distinguished' if np.isfinite(d[1]) else 'no interval'
            lines.append(f'X1b rho {rho} lattice - {fam}: {v}: {d[0]:+.4f} [{d[1]:+.4f}, {d[2]:+.4f}]')
    for (fam, rho), rs in sorted(groups.items()):
        ratio = [r[2]['I'][k35] / r[2]['IG'][k35] for r in rs if r[2]['IG'][k35] > 0]
        m, lo, hi = flow.t_interval(ratio)
        v = 'Gaussian suffices' if (lo > 0.9 and hi < 1.1) else 'shape matters' if (lo > 1 or hi < 1) else 'inconclusive'
        lines.append(f'X1c {fam} rho {rho} {v}: I35 / I_G35 = {m:.3f} [{lo:.3f}, {hi:.3f}]')
    lines.append('# descriptive per family and density: n arrangements, sd(dx) at 35 d, mean I35 (sd), mixing length y_m for Delta = 2 a and '
                 '4 a: median [10 %, 90 %] over arrangements (inf: not mixed by 70 d), and the Gaussian y_m')
    for (fam, rho), rs in sorted(groups.items()):
        cells = [f'{fam} rho {rho} n {len(rs)} sd35 {np.mean([r["sd35"] for r in rs]):.2f}',
                 f'I35 {np.mean(i35(fam, rho)):.3f} ({np.std(i35(fam, rho), ddof=1):.3f})']
        for s in SEPARATIONS:
            ym = np.array([r[s]['ym'] for r in rs])
            ymg = np.array([r[s]['ymG'] for r in rs])
            q = np.quantile(np.where(np.isinf(ym), 1e9, ym), [0.5, 0.1, 0.9], method='lower')
            q = np.where(q >= 1e9, np.inf, q)
            cells.append(f'y_m({s}a) {q[0]:.1f} [{q[1]:.1f}, {q[2]:.1f}] gauss {(lambda q: np.inf if q >= 1e9 else q)(np.quantile(np.where(np.isinf(ymg), 1e9, ymg), 0.5, method='lower')):.1f}')
        lines.append(' | '.join(cells))
    lines.append('# I(y), Delta = 2 a, mean over arrangements, y = ' + ' '.join(map(str, DEPTHS)))
    for (fam, rho), rs in sorted(groups.items()):
        lines.append(f'Iy {fam} {rho} ' + ' '.join(f'{v:.4f}' for v in np.nanmean([r[2]['I'] for r in rs], axis=0)))
    return '\n'.join(lines) + '\n'


def selftest():
    grid = np.arange(-150, 150 + STEP / 2, STEP)
    rng = np.random.default_rng(1)
    ok = True
    for sigma, delta in ((3.0, 4.47), (8.0, 4.47), (15.0, 8.94)):
        x = rng.normal(0, sigma, 200000)
        i_kde = intensity(kde(x, grid), int(round(delta / STEP)))
        i_g = gaussian_intensity(math.hypot(sigma, H), delta, grid)   # the kernel adds its width in quadrature
        ok &= abs(i_kde - i_g) < 0.01 + 0.03 * i_g
        print(f'  sigma {sigma}, Delta {delta}: I kde {i_kde:.4f}, Gaussian {i_g:.4f}')
    ok &= gaussian_intensity(0.3, 10, grid) > 0.99 and gaussian_intensity(100, 1, grid) < 0.001
    print('selftest', 'passed' if ok else 'FAILED')
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--t1', default=str(RUNS / 't1_traj/t1/runs'))
    ap.add_argument('--pilot', default=str(RUNS / 'pilot_traj/pilot/runs'))
    ap.add_argument('--output', default=str(DATA / 'x1/mixing.txt'))
    ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    res = measure(load([a.t1, a.pilot]))
    text = report(res)
    Path(a.output).parent.mkdir(parents=True, exist_ok=True)
    Path(a.output).write_text(text)
    print(text, end='')
    return 0


if __name__ == '__main__':
    sys.exit(main())
