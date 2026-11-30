#!/usr/bin/env python3
"""Arrangements of the pilot for one density, from the stealthy patterns.

    make_arrays.py --rho 0.2 --stealthy DIR --out runs/arrays/pilot (--potential POT | --fit) [-j N]
    make_arrays.py --rho 0.2 --stealthy DIR --out runs/arrays/pilot --only-perturbed   # keep the fluids
    make_arrays.py --rho 0.2 --stealthy DIR --out OUT --potential POT --classes fluid  # no lattices

DIR holds the stealthy patterns of that density (hyper2D with scripts/pilot/stealthy_rho<rho>.in).
In OUT/rho<rho>/ the script writes:
  stealthy/   copies of the stealthy patterns
  perturbed/  as many perturbed triangular lattices (make_lattice --perturb disk:D), same box and N;
              D is calibrated so that the density of V traps (--match v_traps, the default) or of
              passages narrower than the grain (--match passages) at grain diameter --grain
              (default 1) matches the stealthy mean. A single D cannot match both: the lattice
              keeps the orientation of its horizontal rows, and 0.71 of its narrow passages are V
              traps against 0.61-0.67 in the isotropic stealthy and fluid patterns (05/11/2026)
  fluid/      as many matched fluids (make_fluid with --potential, or with a potential fitted here
              by scripts/fit_fluid.sh against 8 stealthy patterns with --fit, ~1 h)
              --classes fluid (or perturbed) generates only that class besides the stealthy copies
  stats/      array_stats of every pattern
  summary.txt the short-range and long-range statistics of the three classes, with the relative
              difference to the stealthy class and a flag where it exceeds 5 %
The perturbed lattice box must be the stealthy box: a = (2 / (sqrt(3) rho))^(1/2), columns =
round(Lx / a), rows = the even number nearest to Ly / (a sqrt(3) / 2). The pilot inputs of
hyper2D use exactly those boxes; any other box is rejected.
"""
import argparse
import math
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
from hgpaths import BIN  # noqa: E402


def header(path):
    h = {}
    for line in open(path):
        if not line.startswith('#'):
            break
        m = re.match(r'^# ([A-Za-z_0-9]+): (.*)$', line)
        if m:
            h[m.group(1)] = m.group(2).strip()
    return h


def run(cmd, **kw):
    r = subprocess.run([str(c) for c in cmd], capture_output=True, text=True, **kw)
    if r.returncode != 0:
        sys.exit(f'{" ".join(map(str, cmd))} failed:\n{r.stderr.strip()}')
    return r.stdout


def stats(obs, out, grains):
    run([BIN / 'array_stats', '--grain', grains, obs, '--output', out])


def read_stats(path, grain):
    h, blocks, cur = {}, {}, None
    for line in open(path):
        if line.startswith('# block:'):
            cur = line.split(':', 1)[1].strip()
            blocks[cur] = []
        elif line.startswith('# ') and ':' in line and cur is None:
            k, v = line[2:].split(':', 1)
            h[k.strip()] = v.strip()
        elif not line.startswith('#') and line.strip() and cur:
            blocks[cur].append([float(x) for x in line.split()])
    g = np.array(blocks['grains'])
    row = g[np.isclose(g[:, 0], grain)][0]
    sk = np.array(blocks['structure_factor'])
    low = sk[(sk[:, 0] > 0) & (sk[:, 0] < 0.3)]
    s0 = float(np.average(low[:, 1], weights=low[:, 2])) if len(low) else math.nan
    return dict(nn_mean=float(h['nn_mean_over_a']), nn_sd=float(h['nn_sd_over_a']),
                alpha=float(h['alpha_numvar']), passages=row[2], v_traps=row[4], S0=s0)


def lattice_geometry(rho, Lx, Ly):
    a = math.sqrt(2 / (math.sqrt(3) * rho))
    dy = a * math.sqrt(3) / 2
    nx = round(Lx / a)
    ny = round(Ly / dy)
    ny += ny % 2
    return a, nx, ny


def perturbed(path, a, nx, ny, R, D, seed):
    run([BIN / 'make_lattice', '--spacing', f'{a:.12g}', '--radius', R, '--columns', nx, '--rows', ny,
         '--perturb', f'disk:{D:.12g}', '--seed', seed, '--output', path])


def calibrate(a, out, alat, nx, ny, R, N, target, jobs, grains):
    """Disk radius D of the perturbed lattice that matches the stealthy mean of a.match."""
    # The mean over n_cal lattices (seeds not used in production, the same at every step, so the
    # count grows monotonically with D), with n_cal such that the stealthy target amounts to ~600
    # events: with 4 lattices of 2444 obstacles the 125 V traps gave a D 2 % high.
    n_cal = int(min(32, max(4, math.ceil(600 / max(target * N, 1e-9)))))
    tmp = out / 'calibration'
    tmp.mkdir(exist_ok=True)
    dmax = (alat - 2 * R) / 2

    def passages(D):
        def one(k):
            p = tmp / f'p{k}.obs'
            perturbed(p, alat, nx, ny, R, D, 900001 + k)
            stats(p, tmp / f'p{k}.stats', grains)
            return read_stats(tmp / f'p{k}.stats', a.grain)[a.match]
        with ThreadPoolExecutor(min(jobs, n_cal)) as ex:
            return float(np.mean(list(ex.map(one, range(n_cal)))))

    lo, hi = 0.15 * alat, 0.999 * dmax
    if passages(hi) < target:
        sys.exit(f'even D = {hi:.4f} (the no-overlap limit) gives less {a.match} than the stealthy ({target:.4f})')
    for _ in range(12):
        mid = (lo + hi) / 2
        if passages(mid) < target:
            lo = mid
        else:
            hi = mid
    shutil.rmtree(tmp)
    return (lo + hi) / 2, n_cal


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    ap.add_argument('--rho', type=float, required=True)
    ap.add_argument('--stealthy', required=True, help='directory of the stealthy patterns')
    ap.add_argument('--out', required=True)
    g = ap.add_mutually_exclusive_group()
    g.add_argument('--potential', help='matched-fluid potential to reuse')
    g.add_argument('--fit', action='store_true', help='fit the potential here (scripts/fit_fluid.sh)')
    ap.add_argument('--classes', default='perturbed,fluid',
                    help='classes generated besides the stealthy copies: perturbed, fluid or both (default)')
    ap.add_argument('--grain', type=float, default=1.0, help='grain diameter of the calibration')
    ap.add_argument('--match', choices=('v_traps', 'passages'), default='v_traps',
                    help='quantity the perturbed lattice matches (default v_traps)')
    ap.add_argument('--only-perturbed', action='store_true',
                    help='regenerate the perturbed lattices and the summary, keep the existing fluids')
    ap.add_argument('--seed-base', type=int, default=1, help='seeds of the perturbed lattices and fluids')
    ap.add_argument('--final-sweeps', type=int, default=20000)
    ap.add_argument('-j', '--jobs', type=int, default=None)
    a = ap.parse_args()
    wanted = set(a.classes.split(','))
    if not wanted or not wanted <= {'perturbed', 'fluid'}:
        ap.error('--classes takes perturbed, fluid or perturbed,fluid')
    do_pert = 'perturbed' in wanted or a.only_perturbed
    has_fluid = 'fluid' in wanted or a.only_perturbed
    make_fluids = has_fluid and not a.only_perturbed
    if make_fluids and not (a.potential or a.fit):
        ap.error('one of --potential and --fit is required to generate fluids (or --only-perturbed)')
    jobs = a.jobs or (__import__('os').cpu_count() or 1)
    tag = f'rho{a.rho:g}'
    out = Path(a.out) / tag
    for sub in ['stealthy', 'stats'] + ['perturbed'] * do_pert + ['fluid'] * has_fluid:
        (out / sub).mkdir(parents=True, exist_ok=True)
    grains = ','.join(f'{x:g}' for x in sorted({0.6, a.grain, 2.0}))

    src = sorted(Path(a.stealthy).glob('*.obs'))
    if not src:
        sys.exit(f'{a.stealthy}: no .obs files')
    hs = [header(f) for f in src]
    if any(h.get('class') != 'stealthy' for h in hs):
        sys.exit('every reference must be class stealthy')
    box = {(h['Lx'], h['Ly'], h['n_obstacles'], h['R']) for h in hs}
    if len(box) != 1:
        sys.exit(f'the stealthy patterns do not share one box: {box}')
    Lx, Ly, N, R = (float(x) for x in box.pop())
    if abs(float(hs[0]['rho_O']) - a.rho) > 1e-6:
        sys.exit(f'the stealthy patterns have rho_O = {hs[0]["rho_O"]}, not {a.rho}')
    alat, nx, ny = lattice_geometry(a.rho, Lx, Ly)
    if nx * ny != int(N) or abs(nx * alat - Lx) > 1e-5 or abs(ny * alat * math.sqrt(3) / 2 - Ly) > 1e-5:
        sys.exit(f'the stealthy box {Lx} x {Ly} (N = {N:g}) is not the perturbed-lattice box '
                 f'{nx * alat:.6f} x {ny * alat * math.sqrt(3) / 2:.6f} (N = {nx * ny}); '
                 'generate the stealthy patterns with scripts/pilot/stealthy_rho*.in')
    M = len(src)
    stealthy = []
    for f in src:
        dst = out / 'stealthy' / f.name
        shutil.copy2(f, dst)
        stealthy.append(dst)
    print(f'{tag}: {M} stealthy patterns, box {Lx:g} x {Ly:g}, N = {N:g}, lattice a = {alat:.6f} ({nx} x {ny})')

    with ThreadPoolExecutor(jobs) as ex:
        list(ex.map(lambda f: stats(f, out / 'stats' / (f.stem + '.stats'), grains), stealthy))
    st = [read_stats(out / 'stats' / (f.stem + '.stats'), a.grain) for f in stealthy]

    # The pilot boxes keep the names <class>_rho<rho>_arrNNN; any other box adds _Lx<Lx> (as hyper2D
    # does), so that several widths can share a bundle.
    suffix = tag + ('' if abs(Lx - 319.5) < 0.2 else f'_Lx{Lx:.6g}')
    D, pert = math.nan, []
    if do_pert:
        target = float(np.mean([s[a.match] for s in st]))
        D, n_cal = calibrate(a, out, alat, nx, ny, R, N, target, jobs, grains)
        print(f'{tag}: disk radius D = {D:.4f} = {D / alat:.4f} a_lattice ({a.match} at d = {a.grain:g}: '
              f'stealthy {target:.4f}; {n_cal} calibration lattices)')
        pert = [out / 'perturbed' / f'perturbed_{suffix}_arr{k:03d}.obs' for k in range(M)]
        with ThreadPoolExecutor(jobs) as ex:
            list(ex.map(lambda k: perturbed(pert[k], alat, nx, ny, R, D, a.seed_base + k), range(M)))

    pot = a.potential
    fluid = [out / 'fluid' / f'fluid_{suffix}_arr{k:03d}.obs' for k in range(M)] if has_fluid else []
    if a.only_perturbed:
        if not all(f.exists() for f in fluid):
            sys.exit(f'--only-perturbed: the {M} fluids are not all in {out / "fluid"}')
        old = out / 'summary.txt'
        prev = [l for l in old.read_text().splitlines() if l.startswith('# fluid: ')] if old.exists() else []
        pot = prev[0][len('# fluid: '):] if prev else header(fluid[0]).get('notes', '(existing fluids)')
    elif make_fluids and a.fit:
        fit = out / 'fit'
        run(['bash', ROOT / 'scripts' / 'fit_fluid.sh', fit, *stealthy[:8]])
        pot = fit / 'fluid.pot'
        shutil.copy2(pot, out / f'fluid_{tag}.pot')
        print(f'{tag}: potential fitted -> {out / f"fluid_{tag}.pot"}')
    if make_fluids:
        refs = [x for f in stealthy for x in ('--reference', f)]
        with ThreadPoolExecutor(jobs) as ex:
            list(ex.map(lambda k: run([BIN / 'make_fluid', *refs, '--potential', pot, '--chains', 1,
                                       '--final-sweeps', a.final_sweeps, '--seed', a.seed_base + k,
                                       '--output', fluid[k]]), range(M)))

    with ThreadPoolExecutor(jobs) as ex:
        list(ex.map(lambda f: stats(f, out / 'stats' / (f.stem + '.stats'), grains),
                    pert + (fluid if make_fluids else [])))
    classes = {'stealthy': st}
    if do_pert:
        classes['perturbed'] = [read_stats(out / 'stats' / (f.stem + '.stats'), a.grain) for f in pert]
    if has_fluid:
        classes['fluid'] = [read_stats(out / 'stats' / (f.stem + '.stats'), a.grain) for f in fluid]
    keys = ['nn_mean', 'nn_sd', 'passages', 'v_traps', 'alpha', 'S0']
    lines = [f'# pilot arrangements, rho_O = {a.rho:g}, box {Lx:g} x {Ly:g}, N = {N:g}, {M} per class '
             f'({", ".join(classes)})']
    if do_pert:
        lines.append(f'# perturbed lattice: a = {alat:.9g}, {nx} x {ny}, disk radius D = {D:.6g} = '
                     f'{D / alat:.4f} a, seeds {a.seed_base}..{a.seed_base + M - 1}, D matched on {a.match}')
    if has_fluid:
        lines.append(f'# fluid: {pot}' if a.only_perturbed else
                     f'# fluid: potential {pot}, final sweeps {a.final_sweeps}, '
                     f'seeds {a.seed_base}..{a.seed_base + M - 1}')
    lines += [f'# passages and v_traps per obstacle at grain d = {a.grain:g}; nn in units of rho_O^(-1/2); '
              'S0 = mean S(k) over 0 < k < 0.3',
              '# columns: class quantity mean sem rel_diff_to_stealthy flag']
    ref = {k: float(np.mean([s[k] for s in st])) for k in keys}
    for cls, lst in classes.items():
        for k in keys:
            v = np.array([s[k] for s in lst])
            m, e = float(np.mean(v)), float(np.std(v, ddof=1) / math.sqrt(len(v)))
            rel = (m - ref[k]) / ref[k] if cls != 'stealthy' and ref[k] and k not in ('alpha', 'S0') else math.nan
            flag = '>5%' if math.isfinite(rel) and abs(rel) > 0.05 else ''
            lines.append(f'{cls} {k} {m:.6g} {e:.3g} {rel:+.4f} {flag}'.rstrip())
    (out / 'summary.txt').write_text('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
