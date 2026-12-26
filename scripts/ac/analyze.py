#!/usr/bin/env python3
"""Correlation between the lateral steps of a single grain (memory of the trajectory between collisions).

    analyze.py [--runs runs/ac/runs] [--arrays runs/arrays] [--output data/ac/correlations.txt] [-j N]

Runs: scripts/sweeps/ac.toml, 420 dilute runs of 1000 grains that record every contact (collisions.dat): stealthy and fluid, 30 arrangements x 2 seeds;
RSA and the perturbed lattice matched on sigma_m, 30 x 1; triangular lattice, 1 x 30 seeds; rho_O = 0.2 and 0.1.

Definitions (lengths in d).
  encounter   first contact, with a normal impulse, of a grain with an obstacle other than that of its previous contact
  step        lateral displacement dx_n between successive encounters. Steps that start at depths 6 to 60 are used; for a grain that is trapped, only
              those that end before it reaches its trap (the depth of the first encounter within 1 d above the last one)
  rho_k       sum dx_n dx_(n+k) / sum dx_n^2, each sum divided by its number of terms, over the pairs of one grain whose intermediate steps are all valid
  F_K         1 + 2 sum_(k <= K) rho_k, the factor by which the correlations multiply the lateral variance of independent steps
One value per arrangement (its seeds pooled; for the lattice, per seed); class value: the mean. Intervals: percentile bootstrap over the
arrangements, 95 %, and 90 % for the difference stealthy - fluid.
"""
import argparse
import re
import sys
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import hgpaths  # noqa: E402
from g1_collisions import load as load_collisions  # noqa: E402
from hg_trajectories import read_trajectories  # noqa: E402

START, END, TRAP_BAND = 6.0, 60.0, 1.0
KMAX, B, SEED = 10, 10000, 20261201
FAMILIES = ('stealthy', 'fluid', 'rsa', 'perturbed-matchs', 'lattice')
NAME = re.compile(r'^([a-z]+(?:-[A-Za-z0-9.]+)?)_rho([0-9.]+)_Lx[0-9.]+_arr([0-9a-f]{8})_seed(\d+)$')


def obstacle_header(path):
    return dict(l[2:].strip().split(': ', 1) for l in open(path) if l.startswith('# ') and ': ' in l)


def run_sums(job):
    """Sums over the grains of one run: number of steps, sum of dx^2, sums and numbers of the products at each separation, grains, trapped, without contact."""
    d, Lx, band_top = job
    _, tr = read_trajectories(Path(d) / 'trajectories.dat')
    c = load_collisions(Path(d) / 'collisions.dat')
    real = c['impulse'] > 0
    order = np.lexsort((c['step_begin'][real], c['grain'][real]))
    g, ob, x, y = (c[k][real][order] for k in ('grain', 'obstacle', 'x', 'y'))
    new = np.ones(len(g), bool)
    new[1:] = (g[1:] != g[:-1]) | (ob[1:] != ob[:-1])
    g, x, depth = g[new].astype(int), x[new], band_top - y[new]
    trapped = np.zeros(int(tr['id'].max()) + 1, bool)
    trapped[tr['id'].astype(int)] = tr['trapped']
    onset = np.full(len(trapped), np.inf)
    edges = np.append(np.flatnonzero(np.append(True, g[1:] != g[:-1])), len(g))
    for a, b in zip(edges[:-1], edges[1:]):
        if trapped[g[a]]:
            onset[g[a]] = depth[a:b][np.argmax(depth[a:b] >= depth[b - 1] - TRAP_BAND)]
    dx = np.diff(x)
    dx -= Lx * np.rint(dx / Lx)
    same = np.flatnonzero(g[1:] == g[:-1])                    # steps, numbered over the run
    ok = (depth[same] >= START) & (depth[same] <= END) & (depth[same + 1] < onset[g[same]])
    idx, s, grain = np.flatnonzero(ok), dx[same][ok], g[same][ok]
    P, M = np.zeros(KMAX), np.zeros(KMAX)
    for k in range(1, KMAX + 1):
        pair = (idx[k:] - idx[:-k] == k) & (grain[k:] == grain[:-k])
        P[k - 1], M[k - 1] = (s[:-k] * s[k:])[pair].sum(), pair.sum()
    return dict(n=float(len(s)), S=(s ** 2).sum(), P=P, M=M, grains=float(len(tr['id'])), trapped=float(tr['trapped'].sum()),
                free=float(len(tr['id']) - len(np.unique(g))))


def load(runs, arrays, jobs):
    """{(family, rho_O): estimates per arrangement}, keys rho (n, 10), F5, F10, trapped, free."""
    arrays = {p.name: p for p in Path(arrays).glob('t1/rho*/*/*.obs')} | {p.name: p for p in Path(arrays).glob('pilot/rho*/*/*.obs')}
    todo, unit = [], []
    for d in sorted(p for p in Path(runs).iterdir() if (p / 'done').exists()):
        fam, rho, sha, seed = NAME.match(d.name).groups()
        par = dict(l.split(':', 1) for l in open(d / 'params.in') if ':' in l and not l.startswith('#'))
        h = obstacle_header(arrays[Path(par['obstacle_file'].strip()).name])
        if not h['sha256_body'].startswith(sha):
            raise SystemExit(f'{d.name}: the obstacle file under {arrays} is not the one of the run')
        todo.append((str(d), float(h['Lx']), float(par['exit_zone']) / float(h['rho_O']) ** 0.5 + float(h['Ly'])))
        unit.append((fam, float(rho), (sha, int(seed) if fam == 'lattice' else 0)))
    with ProcessPoolExecutor(jobs) as ex:
        sums = list(ex.map(run_sums, todo))
    cells = {}
    for (fam, rho, u), s in zip(unit, sums):
        cell = cells.setdefault((fam, rho), {})
        cell[u] = {k: cell[u][k] + v for k, v in s.items()} if u in cell else s
    out = {}
    for key, cell in cells.items():
        q = {k: np.array([cell[u][k] for u in sorted(cell)]) for k in ('n', 'S', 'P', 'M', 'grains', 'trapped', 'free')}
        rho = q['P'] / q['M'] / (q['S'] / q['n'])[:, None]
        out[key] = dict(rho=rho, F5=1 + 2 * rho[:, :5].sum(1), F10=1 + 2 * rho.sum(1), trapped=q['trapped'] / q['grains'], free=q['free'] / q['grains'])
    return out, len(todo)


def generator(name):
    return np.random.default_rng([SEED, zlib.crc32(name.encode())])


def resampled(q, rng):
    return q[rng.integers(0, len(q), (B, len(q)))].mean(1)


def interval(q, rng):
    return q.mean(0), *np.percentile(resampled(q, rng), [2.5, 97.5], axis=0)


def fmt(v, nd=3):
    return f'{v[0]:+.{nd}f} [{v[1]:+.{nd}f}, {v[2]:+.{nd}f}]'


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--runs', default=hgpaths.RUNS / 'ac/runs', type=Path)
    ap.add_argument('--arrays', default=hgpaths.RUNS / 'arrays', type=Path)
    ap.add_argument('--output', default=hgpaths.DATA / 'ac/correlations.txt', type=Path)
    ap.add_argument('-j', '--jobs', type=int, default=None)
    a = ap.parse_args()
    cells, n_runs = load(a.runs, a.arrays, a.jobs)
    out = [f'# scripts/ac/analyze.py: correlation between lateral steps, {n_runs} runs; bootstrap {B}, seed {SEED}',
           '# class rho_O units | F_5 | rho_1 | rho_2 | F_10 | trapped fraction | fraction without contact   [95 % intervals]']
    keys = [(f, r) for f in FAMILIES for r in (0.2, 0.1) if (f, r) in cells]
    for f, r in keys:
        c, rng = cells[(f, r)], generator(f'{"lattice" if f == "lattice" else "AC3-" + f}-{r}')
        if f == 'lattice':                                    # order of the resamplings of the published table
            r1 = interval(c['rho'][:, 0], rng)
            F5, rho = interval(c['F5'], rng), interval(c['rho'], rng)
            rho = [np.concatenate([[q], v[1:]]) for q, v in zip(r1, rho)]
        else:
            F5, rho = interval(c['F5'], rng), interval(c['rho'], rng)
        cols = [F5, [q[0] for q in rho], [q[1] for q in rho]] + [interval(c[k], rng) for k in ('F10', 'trapped', 'free')]
        out.append(f'class {f} {r:g} {len(c["F5"])} | ' + ' | '.join(fmt(q) for q in cols))
    out.append('# difference stealthy - fluid [90 % intervals]')
    for q, label, name, nd in ((lambda c: c['F5'], 'F_5', 'AC1', 3), (lambda c: c['rho'][:, 0], 'rho_1', 'AC2a', 4)):
        for r in (0.2, 0.1):
            if ('stealthy', r) in cells and ('fluid', r) in cells:
                s, f, rng = q(cells[('stealthy', r)]), q(cells[('fluid', r)]), generator(f'{name}-{r}')
                lo, hi = np.percentile(resampled(s, rng) - resampled(f, rng), [5, 95])
                out.append(f'difference {label} {r:g} | {fmt((s.mean() - f.mean(), lo, hi), nd)}')
    out.append('# rho_k, k = 1 ... 10, class means (Fig. 4a,b)')
    out += [f'rho_k {f} {r:g} ' + ' '.join(f'{x:+.4f}' for x in cells[(f, r)]['rho'].mean(0)) for f, r in keys]
    text = '\n'.join(out) + '\n'
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text(text)
    sys.stdout.write(text)


if __name__ == '__main__':
    main()
