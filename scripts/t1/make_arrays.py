#!/usr/bin/env python3
"""Arrangements of stage T1 (order map) for one density.

    make_arrays.py --rho 0.2 --out runs/arrays/t1 [--reuse runs/arrays/pilot/rho0.2] [--M 30] [-j N]

Box: the triangular lattice of that density in the box of the pilot, 133 x 36 at rho_O = 0.2 and
94 x 26 at 0.1 (Lx/a = 143 and 149 with a = rho_O^(-1/2), Ly = 75-77): at the same cost per run the
wide box halves the between-arrangement variance against Lx/a = 40 (minimum detectable effect on
the trapped fraction 6 % against 11 % with M = 30, n = 2000; Lx series, 9/11/2026). Every family
has the same Lx, Ly, N and R = 0.2. --reuse takes the three families that the pilot already
generated with these rules in this box (its stealthy, perturbed and fluid directories become
stealthy-chi0.3, perturbed-matchv and fluid; the files keep their bodies, so their runs are the
pilot's). In
OUT/rho<rho>/ the script writes one directory per family, its files named
<family>_rho<rho>_arrNNN.obs:

  lattice           the triangular lattice (one file)
  stealthy-chi0.1   hyper2D continuum, chi = 0.1 (point convention)
  stealthy-chi0.3   hyper2D continuum, kappa = 0.618 (chi ~ 0.30, the pilots' mask)
  stealthy-chi0.45  hyper2D continuum, kappa = 0.757 (chi ~ 0.45, the cross-validation mask)
  fluid             make_fluid with the matched potential of stealthy chi = 0.3 at that density
                    (data/fluid_control), references the stealthy-chi0.3 patterns
  rsa               make_rsa, exclusion distance 2R
  perturbed-matchw  perturbed lattice, uniform disk of radius D with the mean w_1 of stealthy-chi0.45
  perturbed-matchv  perturbed lattice, uniform disk with the mean density of V traps (grain d = 1)
                    of stealthy-chi0.3: the rule of the pilot
  perturbed-matchs  perturbed lattice, Gaussian displacements of sd S with the mean sigma_m (spread
                    of the hole radii) of stealthy-chi0.1

The three rules put pairs of families at the same order coordinate (hypothesis of collapse):
matchw and chi0.45 share w_1 and differ in sigma_m; matchs and chi0.1 share sigma_m and nearly w_1.
D and S are found by bisection on the mean over 8 calibration lattices (seeds 900001...), which do
not enter production. w_1 and sigma_m are those of scripts/topology/alpha_persistence.py (window
3 d from the open edges). Also written: stats/ (array_stats of every file), inputs/ (the hyper2D
parameter files) and structure.txt (per family: mean and sd over arrangements of w_1, w_0,
sigma_m, the 99th percentile of the hole radii, r_c, V traps, passages, nearest-neighbour mean and
sd, S(k -> 0)).
"""
import argparse
import math
import os
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
from hgpaths import BIN, DATA, HYPER2D  # noqa: E402
sys.path.insert(0, str(ROOT / 'scripts' / 'topology'))
sys.path.insert(0, str(ROOT / 'scripts' / 'pilot'))
import alpha_persistence as ap  # noqa: E402
import make_arrays as pilot  # noqa: E402

R = 0.2
COLUMNS = {0.2: 133, 0.1: 94}
LY_TARGET = 75.0
POTENTIAL = {0.2: DATA / 'fluid_control/fluid_rho0.2_chi0.3.pot',
             0.1: DATA / 'fluid_control/fluid_rho0.1_chi0.3.pot'}
STEALTHY = {'stealthy-chi0.1': ('chi', 0.1, 110000), 'stealthy-chi0.3': ('kappa', 0.618, 130000),
            'stealthy-chi0.45': ('kappa', 0.757, 145000)}  # hyper2D seed base; + 1000000 at rho_O = 0.1
SEEDS = {'perturbed-matchw': 1001, 'perturbed-matchv': 2001, 'perturbed-matchs': 3001, 'fluid': 1, 'rsa': 1}
N_CAL = 8

HYPER2D_INPUT = """# hyper2D 2.2 parameter file written by scripts/t1/make_arrays.py: stage T1, {family}, rho_O = {rho:g}.
mode: continuum
Lx: {Lx:.9g}
Ly: {Ly:.9g}
rho_O: {rho:g}
R: {R:g}
boundary: periodic_x
{key}: {value:g}
weight_power: 2
minimizer: lbfgs
residual_tol: 1e-20
max_iterations: 100000
seed: {seed}
num_threads: 0
realizations: {M}
obs_file: auto
annealing_file: min.dat
sk_file: sk.dat
"""


def run(cmd, **kw):
    r = subprocess.run([str(c) for c in cmd], capture_output=True, text=True, **kw)
    if r.returncode != 0:
        sys.exit(f'{" ".join(map(str, cmd))} failed:\n{r.stderr.strip()}{r.stdout[-2000:]}')
    return r.stdout


def coords(path):
    """w_1, w_0, sigma_m, 99th percentile of the hole radii, r_c (alpha_persistence.py definitions)."""
    h, P = ap.read_obs(path)
    Lx, Ly, N = float(h['Lx']), float(h['Ly']), len(P)
    h0, h1 = ap.periodic_persistence(P, Lx)
    w1 = h1[(h1[:, 3] >= 3) & (h1[:, 3] <= Ly - 3)]
    w0 = h0[(h0[:, 2] >= 3) & (h0[:, 2] <= Ly - 3)]
    rho = N / (Lx * Ly)
    n = rho * Lx * (Ly - 6)
    x0, x1 = ap.lattice_points(rho)
    return dict(w1=math.sqrt(ap.lattice_w2(w1[:, :2], x1, round(2 * n)) / n),
                w0=math.sqrt(ap.lattice_w2(np.column_stack([np.zeros(len(w0)), w0[:, 0]]), x0, round(n)) / n),
                sigma_m=float(w1[:, 1].std()), q99=float(np.quantile(w1[:, 1], 0.99)),
                r_c=float(ap.wrap_radius(P, Lx)))


def describe(path, stats_dir):
    out = stats_dir / (path.stem + '.stats')
    pilot.stats(path, out, '0.6,1,2')
    return {**coords(path), **pilot.read_stats(out, 1.0)}


def main():
    a = argparse.ArgumentParser(description=__doc__.split('\n\n')[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    a.add_argument('--rho', type=float, required=True, choices=(0.2, 0.1))
    a.add_argument('--out', required=True)
    a.add_argument('--M', type=int, default=30, help='arrangements per disordered family')
    a.add_argument('--reuse', help='pilot directory of this density (stealthy, perturbed, fluid)')
    a.add_argument('--hyper2d', default=str(HYPER2D))
    a.add_argument('--final-sweeps', type=int, default=20000)
    a.add_argument('-j', '--jobs', type=int, default=os.cpu_count())
    args = a.parse_args()
    rho, M = args.rho, args.M
    at = ap.lattice_spacing(rho)
    dy = at * math.sqrt(3) / 2
    rows = round(LY_TARGET / dy)
    rows += rows % 2
    cols = COLUMNS[rho]
    Lx, Ly, N = cols * at, rows * dy, cols * rows
    tag = f'rho{rho:g}'
    out = Path(args.out) / tag
    stats_dir = out / 'stats'
    for d in ('inputs', 'stats'):
        (out / d).mkdir(parents=True, exist_ok=True)
    name = lambda fam, k: out / fam / f'{fam}_{tag}_arr{k:03d}.obs'  # noqa: E731
    print(f'{tag}: box {Lx:.6f} x {Ly:.6f}, N = {N}, lattice a = {at:.8f} ({cols} x {rows}), M = {M}')

    # reused pilot families
    fams, reused = {}, {}
    if args.reuse:
        for src, fam in (('stealthy', 'stealthy-chi0.3'), ('perturbed', 'perturbed-matchv'), ('fluid', 'fluid')):
            files = sorted((Path(args.reuse) / src).glob('*.obs'))
            if len(files) != M:
                sys.exit(f'{args.reuse}/{src}: {len(files)} files, expected {M}')
            (out / fam).mkdir(exist_ok=True)
            fams[fam] = []
            for k, f in enumerate(files):
                h = pilot.header(f)
                if abs(float(h['Lx']) - Lx) > 1e-4 or abs(float(h['Ly']) - Ly) > 1e-4 or int(h['n_obstacles']) != N:
                    sys.exit(f'{f}: box {h["Lx"]} x {h["Ly"]}, N = {h["n_obstacles"]} is not the T1 box')
                shutil.copy2(f, name(fam, k))
                fams[fam].append(name(fam, k))
            reused[fam] = f'{args.reuse}/{src}'
            print(f'{fam}: {M} files reused from {args.reuse}/{src}')
        note = [l for l in (Path(args.reuse) / 'summary.txt').read_text().splitlines() if l.startswith('# perturbed')]
        reused['perturbed-matchv'] += f' ({note[0][2:]})' if note else ''

    # stealthy families (hyper2D writes in its working directory)
    for fam, (key, value, seed) in STEALTHY.items():
        if fam in fams:
            continue
        inp = out / 'inputs' / f'{fam}.in'
        inp.write_text(HYPER2D_INPUT.format(family=fam, rho=rho, Lx=Lx, Ly=Ly, R=R, key=key, value=value,
                                            seed=seed + (1000000 if rho == 0.1 else 0), M=M))
        work = out / 'work' / fam
        shutil.rmtree(work, ignore_errors=True)
        work.mkdir(parents=True)
        run([args.hyper2d, inp.resolve()], cwd=work)
        files = sorted(work.glob('*.obs'))
        if len(files) != M:
            sys.exit(f'{fam}: hyper2D wrote {len(files)} patterns, expected {M}')
        (out / fam).mkdir(exist_ok=True)
        fams[fam] = []
        for k, f in enumerate(files):
            shutil.copy2(f, name(fam, k))
            fams[fam].append(name(fam, k))
        print(f'{fam}: {M} patterns ({key} = {value:g})')
    shutil.rmtree(out / 'work', ignore_errors=True)
    first = [f for v in fams.values() for f in v]
    with ThreadPoolExecutor(args.jobs) as ex:
        desc = dict(zip(first, ex.map(lambda f: describe(f, stats_dir), first)))
    mean = lambda fam, q: float(np.mean([desc[f][q] for f in fams[fam]]))  # noqa: E731

    # perturbed lattices, calibrated on the structure of the stealthy families
    cal = out / 'calibration'
    cal.mkdir(exist_ok=True)

    def lattice(path, kind, size, seed):
        run([BIN / 'make_lattice', '--spacing', f'{at:.12g}', '--radius', R, '--columns', cols, '--rows', rows,
             '--perturb', f'{kind}:{size:.12g}', '--seed', seed, '--output', path])

    def calibrate(kind, q, target, lo, hi):
        def value(size):
            def one(k):
                p = cal / f'{kind}{k}.obs'
                lattice(p, kind, size, 900001 + k)
                return describe(p, cal)[q]
            with ThreadPoolExecutor(min(args.jobs, N_CAL)) as ex:
                return float(np.mean(list(ex.map(one, range(N_CAL)))))
        if not value(lo) < target < value(hi):
            sys.exit(f'{kind} on {q}: target {target:.5g} outside [{value(lo):.5g}, {value(hi):.5g}]')
        for _ in range(14):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if value(mid) < target else (lo, mid)
        return 0.5 * (lo + hi)

    dmax = 0.999 * (at - 2 * R) / 2
    rules = {'perturbed-matchw': ('disk', 'w1', mean('stealthy-chi0.45', 'w1'), 0.02 * at, dmax),
             'perturbed-matchv': ('disk', 'v_traps', mean('stealthy-chi0.3', 'v_traps'), 0.1 * at, dmax),
             'perturbed-matchs': ('gauss', 'sigma_m', mean('stealthy-chi0.1', 'sigma_m'), 0.05 * at, 0.8 * at)}
    sizes = {}
    for fam, (kind, q, target, lo, hi) in rules.items():
        if fam in fams:
            continue
        size = calibrate(kind, q, target, lo, hi)
        sizes[fam] = (kind, size, q, target)
        print(f'{fam}: {kind} {size:.6f} = {size / at:.4f} a_t ({q} of the target {target:.5g})')
        (out / fam).mkdir(exist_ok=True)
        fams[fam] = [name(fam, k) for k in range(M)]
        with ThreadPoolExecutor(args.jobs) as ex:
            list(ex.map(lambda k: lattice(fams[fam][k], kind, size, SEEDS[fam] + k), range(M)))
    shutil.rmtree(cal)

    # matched fluid, RSA, lattice
    if 'fluid' not in fams:
        (out / 'fluid').mkdir(exist_ok=True)
        fams['fluid'] = [name('fluid', k) for k in range(M)]
        refs = [x for f in fams['stealthy-chi0.3'] for x in ('--reference', f)]
        with ThreadPoolExecutor(args.jobs) as ex:
            list(ex.map(lambda k: run([BIN / 'make_fluid', *refs, '--potential', POTENTIAL[rho], '--chains', 1,
                                       '--final-sweeps', args.final_sweeps, '--seed', SEEDS['fluid'] + k,
                                       '--output', fams['fluid'][k]]), range(M)))
    (out / 'rsa').mkdir(exist_ok=True)
    fams['rsa'] = [name('rsa', k) for k in range(M)]
    for k in range(M):
        run([BIN / 'make_rsa', '--lx', f'{Lx:.12g}', '--ly', f'{Ly:.12g}', '--n', N, '--radius', R,
             '--seed', SEEDS['rsa'] + k, '--output', fams['rsa'][k]])
    (out / 'lattice').mkdir(exist_ok=True)
    fams['lattice'] = [name('lattice', 0)]
    run([BIN / 'make_lattice', '--spacing', f'{at:.12g}', '--radius', R, '--columns', cols, '--rows', rows,
         '--output', fams['lattice'][0]])
    rest = [f for v in fams.values() for f in v if f not in desc]
    with ThreadPoolExecutor(args.jobs) as ex:
        desc.update(zip(rest, ex.map(lambda f: describe(f, stats_dir), rest)))

    keys = ['w1', 'w0', 'sigma_m', 'q99', 'r_c', 'v_traps', 'passages', 'nn_mean', 'nn_sd', 'S0']
    order = ['lattice', 'perturbed-matchw', 'perturbed-matchv', 'perturbed-matchs', 'stealthy-chi0.45',
             'stealthy-chi0.3', 'stealthy-chi0.1', 'fluid', 'rsa']
    lines = [f'# T1 arrangements, rho_O = {rho:g}, box {Lx:.9g} x {Ly:.9g}, N = {N}, R = {R:g}, '
             f'lattice a = {at:.9g} ({cols} x {rows})']
    for fam, src in reused.items():
        lines.append(f'# {fam}: reused, {src}')
    for fam, (kind, size, q, target) in sizes.items():
        lines.append(f'# {fam}: {kind} {size:.6g} = {size / at:.4f} a_t, matched on {q} = {target:.5g}, '
                     f'seeds {SEEDS[fam]}..{SEEDS[fam] + M - 1}')
    if 'fluid' not in reused:
        lines.append(f'# fluid: potential data/fluid_control/{POTENTIAL[rho].name}, final sweeps {args.final_sweeps}, '
                     f'seeds 1..{M}')
    lines += [f'# rsa: exclusion 2R, seeds 1..{M}',
              '# w1, w0: Wasserstein distance per obstacle to the lattice diagram; sigma_m, q99: spread and '
              '99th percentile of the hole radii; r_c: wall radius; v_traps, passages: per obstacle at d = 1; '
              'nn in units of rho_O^(-1/2); S0: mean S(k) over 0 < k < 0.3',
              '# columns: family M then mean and sd over arrangements of ' + ' '.join(keys)]
    for fam in order:
        v = np.array([[desc[f][k] for k in keys] for f in fams[fam]])
        sd = v.std(0, ddof=1) if len(v) > 1 else np.zeros(len(keys))
        lines.append(f'{fam} {len(v)} ' + ' '.join(f'{m:.5g} {s:.3g}' for m, s in zip(v.mean(0), sd)))
    (out / 'structure.txt').write_text('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
