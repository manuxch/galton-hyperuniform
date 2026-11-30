#!/usr/bin/env python3
"""Preregistered tests of stage T1 (stage t1).

    collapse.py --structure S_RHO0.2 S_RHO0.1 --collect DIR [DIR ...] [--output FILE]
                [--bootstrap 10000] [--seed 1] [--alpha 0.05] [--power 0.8]

--structure: the structure tables of scripts/t1/make_arrays.py (family coordinates w_1 and sigma_m,
the means over arrangements). --collect: directories of per-arrangement tables <condition>.arr
(galton_stats --per-arrangement, written by launch.py collect), from the T1 sweep and from the
pilot. A condition <family>_rho<rho>_Lx<Lx> names its family; the pilot's stealthy, perturbed and
fluid are stealthy-chi0.3, perturbed-matchv and fluid.

For each primary observable (trapped_fraction, D_eff, v_y_fit) and density (six cases):

  family mean   mean over arrangements of the per-arrangement values; its error s_f, the standard
                deviation of that mean over resamplings of the arrangements. Each per-arrangement
                value already carries its trajectory noise, so resampling arrangements gives the
                error of the two-stage design (the inner level of a nested bootstrap adds nothing to
                the error of the mean). A family whose values are all equal (no trapping at all) or
                with one arrangement (the lattice) gets s_f = its trajectory error, floored at
                1 / (trajectories of the family).
  MDE           minimum detectable difference between two families of M = 30, n = 2000
                (compare_classes.mde), with var_b and var_w averaged over the disordered families.
  H1a           weighted least squares (weights 1/s_f^2) of the eight disordered families on
                1, w_1, w_1^2; Q = sum (r_f / s_f)^2 against chi^2 with 5 degrees of freedom. The case
                refutes if p_Q passes Holm over the six cases and max |r_f| > MDE. Direct pair:
                perturbed-matchw against stealthy-chi0.45 (same w_1): bootstrap difference of means;
                refutes if p passes Holm over the six cases and |difference| > MDE.
  H1b           (reported always, decisive only if H1a is refuted) the same on 1, w_1, sigma_m,
                sigma_m^2, chi^2 with 4 degrees of freedom; direct pair perturbed-matchs against
                stealthy-chi0.1, with the difference predicted by the fit subtracted.
  H2            pairs perturbed-matchw / stealthy-chi0.45 and perturbed-matchs / stealthy-chi0.1, raw
                differences; confirmed if any of the twelve passes Holm and exceeds the MDE.

The lattice is not fitted (one arrangement, no trapping, deterministic channels): it is reported.
--selftest builds synthetic tables (no dependence on the structure; exact collapse on w_1; collapse
broken by one family; collapse on sigma_m only) and checks the verdicts.
"""
import argparse
import math
import re
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy.stats import chi2

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import compare_classes as cc  # noqa: E402
from hgpaths import DATA  # noqa: E402

OBS = ['trapped_fraction', 'D_eff', 'v_y_fit']
DISORDERED = ['perturbed-matchw', 'perturbed-matchv', 'perturbed-matchs', 'stealthy-chi0.45', 'stealthy-chi0.3',
              'stealthy-chi0.1', 'fluid', 'rsa']
FAMILIES = ['lattice'] + DISORDERED
ALIAS = {'stealthy': 'stealthy-chi0.3', 'perturbed': 'perturbed-matchv', 'fluid': 'fluid'}
PAIR_A = ('perturbed-matchw', 'stealthy-chi0.45')
PAIR_B = ('perturbed-matchs', 'stealthy-chi0.1')


def read_structure(path):
    rho, coords = None, {}
    for line in open(path):
        m = re.search(r'rho_O = ([0-9.]+)', line)
        if line.startswith('#'):
            if m and rho is None:
                rho = float(m.group(1))
            continue
        f = line.split()
        coords[f[0]] = (float(f[2]), float(f[6]))      # w1, sigma_m (means)
    if rho is None or set(coords) != set(FAMILIES):
        sys.exit(f'{path}: not a T1 structure table')
    return rho, coords


def read_collect(dirs):
    """{(family, rho): {observable: (values, se, n)}}"""
    out = {}
    for d in dirs:
        for f in sorted(Path(d).glob('*.arr')):
            m = re.fullmatch(r'(.+)_rho([0-9.]+)_Lx[0-9.]+', f.stem)
            if not m:
                continue
            fam = ALIAS.get(m.group(1), m.group(1))
            key = (fam, float(m.group(2)))
            if key in out:
                sys.exit(f'{f}: family {fam} at rho {m.group(2)} appears twice')
            table, _, _ = cc.read_table(f)
            out[key] = {o: table[(o, '-')] for o in OBS}
    return out


def family_stats(v, se, n, B, rng):
    ok = np.isfinite(v) & np.isfinite(se)
    v, se, n = v[ok], se[ok], n[ok]
    mean = float(v.mean())
    if len(v) > 1:
        s = float(v[rng.integers(0, len(v), size=(B, len(v)))].mean(1).std())
    else:
        s = float(se[0])
    if s == 0:
        s = float(np.sqrt(np.mean(se ** 2) / len(v))) if np.any(se > 0) else 0.0
    return mean, max(s, 1.0 / n.sum())


def wls(X, y, s):
    w = 1 / s
    beta, *_ = np.linalg.lstsq(X * w[:, None], y * w, rcond=None)
    r = y - X @ beta
    return beta, r, float(((r / s) ** 2).sum())


def holm(p, alpha):
    """Rejections of Holm's step-down procedure."""
    order = np.argsort(p)
    rej = np.zeros(len(p), bool)
    for k, i in enumerate(order):
        if p[i] < alpha / (len(p) - k):
            rej[i] = True
        else:
            break
    return rej


def pair_p(a, b, B, rng, shift=0.0):
    diff, _, _ = cc.bootstrap(a, b, B, rng)
    d = diff - shift
    d = d[np.isfinite(d)]
    return max(min(1.0, 2 * min(np.mean(d <= 0), np.mean(d >= 0))), 1 / B), float(np.mean(diff) - shift)


def analyse(structures, collect, B, seed, alpha, power):
    rng = np.random.default_rng(seed)
    lines, cases = [], []
    verdict = {}
    for rho, coords in structures:
        for o in OBS:
            data = {f: collect[(f, rho)][o] for f in FAMILIES if (f, rho) in collect}
            missing = [f for f in FAMILIES if f not in data]
            if missing:
                sys.exit(f'rho {rho}: no tables for {missing}')
            st = {f: family_stats(*data[f], B, rng) for f in FAMILIES}
            cs = [cc.class_stats(*data[f]) for f in DISORDERED]
            pooled = dict(var_b=float(np.nanmean([c['var_b'] for c in cs])),
                          var_w=float(np.nanmean([c['var_w'] for c in cs])))
            mde, _ = cc.mde(pooled, pooled, 30, 2000, alpha, power)
            y = np.array([st[f][0] for f in DISORDERED])
            s = np.array([st[f][1] for f in DISORDERED])
            w1 = np.array([coords[f][0] for f in DISORDERED])
            sm = np.array([coords[f][1] for f in DISORDERED])
            fits = {}
            for name, X, dof in (('H1a', np.column_stack([np.ones(8), w1, w1 ** 2]), 5),
                                 ('H1b', np.column_stack([np.ones(8), w1, sm, sm ** 2]), 4)):
                beta, r, Q = wls(X, y, s)
                fits[name] = dict(beta=beta, r=r, Q=Q, p=float(chi2.sf(Q, dof)), dof=dof, X=X)
            ia, ib = DISORDERED.index(PAIR_B[0]), DISORDERED.index(PAIR_B[1])
            pred_b = float((fits['H1b']['X'][ia] - fits['H1b']['X'][ib]) @ fits['H1b']['beta'])
            pa, da = pair_p(data[PAIR_A[1]], data[PAIR_A[0]], B, rng)
            pb, db = pair_p(data[PAIR_B[1]], data[PAIR_B[0]], B, rng)
            pb1, db1 = pair_p(data[PAIR_B[1]], data[PAIR_B[0]], B, rng, shift=pred_b)
            cases.append(dict(rho=rho, obs=o, mde=mde, st=st, fits=fits, pa=pa, da=da, pb=pb, db=db, pb1=pb1, db1=db1))
    m = len(cases)
    p = lambda k: np.array([c[k] if k in c else c['fits'][k[:3]]['p'] for c in cases])  # noqa: E731
    rej = {k: holm(np.array([c['fits'][k]['p'] for c in cases]), alpha) for k in ('H1a', 'H1b')}
    rej_pa = holm(p('pa'), alpha)
    rej_pb1 = holm(p('pb1'), alpha)
    rej_h2 = holm(np.concatenate([p('pa'), p('pb')]), alpha)
    out = ['# collapse.py: preregistered tests of T1; Holm at alpha = '
           f'{alpha:g} over the {m} cases of each test, MDE for M = 30, n = 2000, power {power:g}; '
           f'{B} bootstrap resamplings, seed {seed}']
    for k, c in enumerate(cases):
        out.append(f'\n## rho_O = {c["rho"]:g}, {c["obs"]}: MDE {c["mde"]:.4g}')
        out.append('# family mean s_f residual_H1a residual_H1b')
        for f in FAMILIES:
            mean, sf = c['st'][f]
            if f in DISORDERED:
                i = DISORDERED.index(f)
                out.append(f'{f} {mean:.6g} {sf:.3g} {c["fits"]["H1a"]["r"][i]:+.4g} {c["fits"]["H1b"]["r"][i]:+.4g}')
            else:
                out.append(f'{f} {mean:.6g} {sf:.3g} (not fitted)')
        for name in ('H1a', 'H1b'):
            fz = c['fits'][name]
            big = float(np.abs(fz['r']).max())
            c[name + '_refutes'] = bool(rej[name][k] and big > c['mde'])
            out.append(f'# {name}: beta {" ".join(f"{b:+.5g}" for b in fz["beta"])}; Q = {fz["Q"]:.3g} '
                       f'(chi2, {fz["dof"]} dof), p = {fz["p"]:.3g}, Holm {"rejects" if rej[name][k] else "keeps"}, '
                       f'max |r| = {big:.4g} {">" if big > c["mde"] else "<="} MDE -> '
                       f'{"refutes" if c[name + "_refutes"] else "does not refute"}')
        c['pairA_refutes'] = bool(rej_pa[k] and abs(c['da']) > c['mde'])
        c['pairB1_refutes'] = bool(rej_pb1[k] and abs(c['db1']) > c['mde'])
        out.append(f'# pair {PAIR_A[0]} - {PAIR_A[1]} (same w_1): {c["da"]:+.4g}, p = {c["pa"]:.3g} -> '
                   f'{"refutes H1a" if c["pairA_refutes"] else "does not refute H1a"}')
        out.append(f'# pair {PAIR_B[0]} - {PAIR_B[1]} minus the H1b prediction: {c["db1"]:+.4g}, p = {c["pb1"]:.3g} '
                   f'-> {"refutes H1b" if c["pairB1_refutes"] else "does not refute H1b"}')
        out.append(f'# H2 raw differences: {PAIR_A[0]} - {PAIR_A[1]} {c["da"]:+.4g} (p {c["pa"]:.3g}), '
                   f'{PAIR_B[0]} - {PAIR_B[1]} {c["db"]:+.4g} (p {c["pb"]:.3g})')
    h2 = [bool(rej_h2[k] and abs(c['da']) > c['mde']) or bool(rej_h2[m + k] and abs(c['db']) > c['mde'])
          for k, c in enumerate(cases)]
    verdict['H1a'] = 'refuted' if any(c['H1a_refutes'] or c['pairA_refutes'] for c in cases) else 'not refuted'
    verdict['H1b'] = ('not tested (H1a holds)' if verdict['H1a'] == 'not refuted' else
                      'refuted' if any(c['H1b_refutes'] or c['pairB1_refutes'] for c in cases) else 'not refuted')
    verdict['H2'] = 'confirmed' if any(h2) else 'not confirmed'
    out.append('\n# verdict: ' + '; '.join(f'{k} {v}' for k, v in verdict.items()))
    return '\n'.join(out) + '\n', verdict


def synthetic(dirs, rule, rng):
    """Tables of the nine families at both densities; observable = rule(family, w1, sigma_m, obs)."""
    M, n = 30, 2000
    for rho, coords, d in dirs:
        Path(d).mkdir(parents=True, exist_ok=True)
        for f in FAMILIES:
            w1, sm = coords[f]
            Mf = 1 if f == 'lattice' else M
            with open(Path(d) / f'{f}_rho{rho:g}_Lx319.5.arr', 'w') as h:
                h.write('# synthetic\n# columns: sha256_body n observable where value se\n')
                for k in range(Mf):
                    sha = f'{abs(hash((f, rho))) % 16 ** 8:08x}{k:056x}'
                    for o in OBS:
                        mu, sb, sw = rule(f, w1, sm, o)
                        se = sw / math.sqrt(n)
                        v = mu + rng.normal(0, sb) + rng.normal(0, se)
                        h.write(f'{sha} {n} {o} - {v!r} {se!r}\n')


def selftest():
    here = DATA / 't1'
    structures = [read_structure(here / f'structure_rho{r}.txt') for r in ('0.2', '0.1')]
    scale = {'trapped_fraction': (0.2, 0.01, 0.4), 'D_eff': (2.5, 0.08, 4.0), 'v_y_fit': (0.87, 0.002, 0.3)}

    def on_w1(f, w1, sm, o, bump=None):
        mu0, sb, sw = scale[o]
        mu = mu0 * (1 + 3 * (w1 - 0.2) + 20 * (w1 - 0.2) ** 2)
        if f == bump:
            mu *= 1.25
        return mu, sb, sw

    def on_sigma(f, w1, sm, o):
        mu0, sb, sw = scale[o]
        return mu0 * (1 + 1.5 * sm - 0.8 * sm ** 2), sb, sw

    def flat(f, w1, sm, o):
        return scale[o]

    checks = [('no dependence on the structure', flat, {'H1a': 'not refuted', 'H2': 'not confirmed'}),
              ('exact collapse on w_1', lambda *a: on_w1(*a), {'H1a': 'not refuted'}),
              ('collapse on w_1 broken by stealthy-chi0.45 (+25 %)', lambda *a: on_w1(*a, bump='stealthy-chi0.45'),
               {'H1a': 'refuted', 'H2': 'confirmed'}),
              ('collapse on sigma_m only', on_sigma, {'H1a': 'refuted', 'H1b': 'not refuted', 'H2': 'confirmed'})]
    bad = 0
    for k, (what, rule, want) in enumerate(checks):
        with tempfile.TemporaryDirectory() as tmp:
            dirs = [(rho, coords, Path(tmp) / f'r{rho:g}') for rho, coords in structures]
            synthetic(dirs, rule, np.random.default_rng(10 + k))
            _, v = analyse(structures, read_collect([d for _, _, d in dirs]), 2000, 1, 0.05, 0.8)
        ok = all(v[h] == w for h, w in want.items())
        bad += not ok
        print(('ok    ' if ok else 'FAIL  ') + f'{what}: {v}')
    if bad:
        sys.exit(f'selftest: {bad} failure(s)')
    print('selftest passed')


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    ap.add_argument('--structure', nargs='+')
    ap.add_argument('--collect', nargs='+')
    ap.add_argument('--output')
    ap.add_argument('--bootstrap', type=int, default=10000)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--alpha', type=float, default=0.05)
    ap.add_argument('--power', type=float, default=0.8)
    ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()
    if a.selftest:
        selftest()
        return
    if not a.structure or not a.collect:
        ap.error('--structure and --collect are required')
    text, _ = analyse([read_structure(p) for p in a.structure], read_collect(a.collect), a.bootstrap, a.seed,
                      a.alpha, a.power)
    if a.output:
        Path(a.output).write_text(text)
    sys.stdout.write(text)


if __name__ == '__main__':
    main()
