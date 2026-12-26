#!/usr/bin/env python3
"""Crossing field of the dense plume: spatial arrangement of its maxima and distance between persistence diagrams (stealthy against matched fluid).

    analyze.py [--runs runs/ex_hpt] [--arrays runs/arrays] [--output data/crossing_field/tests.txt] [--work DIR] [--p2d BIN]
    analyze.py --floor [--lattice-runs runs/ex_tri_hpt] ...      recompute the noise floor TAU instead of the tests

Runs: scripts/sweeps/ex_hpt.toml, 10 stealthy and 10 fluid arrangements x 5 seeds, 2000 grains from a central source, first passage recorded
at 298 depths y = 0.25 ... 74.5. The arrangement arr000 of each class was used to choose the analysis and enters only the pooled mean profile and the noise
floor; the comparison is between the other 9 + 9. Lengths in d; a = rho_O^(-1/2) = 2.236.

Field of a run. counts[j, i] is the number of grains whose first passage below depth y_j falls in the pixel i (0.25 wide). The mean profile M is the
sum over the 100 runs, both classes together, smoothed (Gaussian, sd 0.5 in x and 1 in y). M is warped row by row to the centre, width and number of
grains of the plume of the run, which removes its drift and broadening: M_env. With S the Gaussian of sd 0.25 a restricted to the pixels that the centre of a
grain can reach (farther than R + 1/2 from every obstacle), the field is delta = S[counts] / S[M_env] - 1. It is analysed in the window |x - x_source| <= 2 sd(y),
6 <= y <= 66.

Features. H0 of the superlevel filtration (persistence2D, filtration: field); a feature is a finite bar with persistence above TAU, placed at the
maximum that creates it. TAU is the noise floor: the persistence that at most one bar per field exceeds, on average, in the difference of the fields of two seeds of
one arrangement.

Tests, all with the exact enumeration of the C(18, 9) = 48620 assignments of the class label to the arrangements:
  arrangement of the maxima   ell_A = mean over L = 8 and 16 of ln(v / v0), v the number variance over mean of the features in squares of side L and v0 that of a
        Poisson process with the same smoothed intensity (200 realisations per run). Hyperuniform-like suppression gives lower ell. One-sided
  distance between diagrams   D(A, B) = mean W_2 distance between the sublevel H0 diagrams of the runs of A and B; statistic: mean D between classes minus
        mean D within classes. One-sided
  number of features          mean per run and class, two-sided
"""
import argparse
import itertools
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter, gaussian_filter1d
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent / 'topology'))
import hgpaths  # noqa: E402
from alpha_persistence import _diag, wasserstein  # noqa: E402
from hg_trajectories import read_trajectories  # noqa: E402

PIX = 0.25
LX, X_SOURCE = 319.573918, 159.786959
A = 1 / np.sqrt(0.2)
SMOOTH = 0.25 * A / PIX                    # sd of the kernel, pixels
R_REACH = 0.7                              # R + 1/2
K_WINDOW, Y0, Y1 = 2.0, 6.0, 66.0
DEPTHS = PIX * (np.arange(298) + 1)
NX = int(LX / PIX)
TAU = 0.76418                              # --floor recomputes it
SIDES, SIDES_TEST = (2, 3, 4, 6, 8, 12, 16, 20, 24, 28), (8, 16)
NREAL, SEED = 200, 20261208
RUN = re.compile(r'^(stealthy|fluid|lattice)-.*_arr([0-9a-f]{8})_seed(\d+)$')


# ------------------------------------------------------------------------------------------------ runs and obstacle files
def list_runs(root):
    """Runs of a sweep directory (launch.py): dict(cls, sha, seed, dir, obs), from its manifest.dat."""
    out = []
    for line in open(Path(root) / 'manifest.dat'):
        if line.strip() and not line.startswith('#'):
            name, _, obs, sha, _ = line.split()
            m = RUN.match(name)
            out.append(dict(name=name, cls=m[1], sha=sha, seed=int(m[3]), dir=Path(root) / 'runs' / name, index=re.search(r'_arr(\d{3})', Path(obs).name)[1]))
    return out


def run_counts(m):
    """Crossings per (depth, x pixel) of a run, and its number of trapped grains."""
    head, c = read_trajectories(m['dir'] / 'trajectories.dat')
    if head['obstacle_sha256_body'] != m['sha']:
        raise SystemExit(f'{m["dir"]}: obstacle file differs from the manifest')
    names = [k for k in c if k.startswith('dx_at_')]
    if not np.allclose([float(k[6:]) for k in names], DEPTHS):
        raise SystemExit(f'{m["dir"]}: unexpected sample depths')
    counts = np.zeros((len(DEPTHS), NX), int)
    for j, k in enumerate(names):
        x = np.mod(c['x_inject'] + c[k], LX)
        i = np.floor(x[np.isfinite(x)] / PIX).astype(int)
        counts[j] = np.bincount(i[i < NX], minlength=NX)
    return counts, int(head['trapped'])


def reachable(arrays, sha, cache={}):
    """Mask (depth, x pixel) of the pixels farther than R + 1/2 from every obstacle of the arrangement with this sha256_body."""
    if not cache:
        for p in [*sorted(Path(arrays, 'b1/d1').glob('*/*.obs')), *sorted(Path(arrays, 't1/rho0.2/lattice').glob('*.obs'))]:
            head = dict(l[2:].strip().split(': ', 1) for l in open(p) if l.startswith('# ') and ': ' in l)
            cache[head['sha256_body']] = (p, float(head['Ly']))
    if isinstance(cache.get(sha), tuple):
        path, ly = cache[sha]
        xy = np.loadtxt(path, comments='#')[:, :2]
        o = np.column_stack([xy[:, 0] % LX, ly - xy[:, 1]])
        tree = cKDTree(np.vstack([o - [LX, 0], o, o + [LX, 0]]))
        gx, gy = np.meshgrid((np.arange(NX) + 0.5) * PIX, DEPTHS)
        cache[sha] = (tree.query(np.column_stack([gx.ravel(), gy.ravel()]))[0] >= R_REACH).reshape(gx.shape)
    if sha not in cache:
        raise SystemExit(f'no obstacle file with sha256_body {sha[:8]} under {arrays}')
    return cache[sha]


# ------------------------------------------------------------------------------------------------ the field
def lateral(counts):
    """Mean and sd of the plume in each row, about the source."""
    u = ((np.arange(NX) + 0.5) * PIX - X_SOURCE + LX / 2) % LX - LX / 2
    n = counts.sum(1).astype(float)
    with np.errstate(invalid='ignore', divide='ignore'):
        mu = (counts * u).sum(1) / n
        return mu, np.sqrt((counts * (u - mu[:, None]) ** 2).sum(1) / n)


class Pooled:
    """Mean profile of all the runs and the plume window."""

    def __init__(self, counts, n_runs):
        self.M = gaussian_filter(counts / n_runs, (1.0 / PIX, 0.5 / PIX), mode=('nearest', 'wrap'), truncate=4.0)
        self.mu, self.sd = lateral(counts)
        ok = DEPTHS >= 2.0
        fit = np.polyfit(np.sqrt(DEPTHS[ok]), self.sd[ok] ** 2, 3)
        width = K_WINDOW * np.sqrt(np.polyval(fit, np.sqrt(DEPTHS)))
        u = np.abs((np.arange(NX) + 0.5) * PIX - X_SOURCE)
        mask = (u <= width[:, None]) & (DEPTHS >= Y0 - 1e-9)[:, None] & (DEPTHS <= Y1 + 1e-9)[:, None]
        rows, cols = np.flatnonzero(mask.any(1)), np.flatnonzero(mask.any(0))
        self.box = slice(rows[0], rows[-1] + 1), slice(cols[0], cols[-1] + 1)
        self.mask = mask[self.box]
        self.corner = cols[0] * PIX, DEPTHS[rows[0]] - PIX / 2       # lower-left corner of the box (x, depth)

    def warped(self, counts):
        """M with the centre, the width and the number of grains of the run in each row (these smoothed over 4 d in depth)."""
        mu, sd = lateral(counts)
        mu, sd, n = (gaussian_filter1d(v, 4.0 / PIX, mode='nearest') for v in (mu, sd, counts.sum(1).astype(float)))
        x = (np.arange(NX) + 0.5) * PIX
        out = np.empty_like(self.M)
        for j in range(len(DEPTHS)):
            r = self.sd[j] / sd[j]
            out[j] = np.interp(X_SOURCE + self.mu[j] + (x - X_SOURCE - mu[j]) * r, x, self.M[j], period=LX) * r * n[j] / self.M[j].sum()
        return out

    def field(self, counts, free):
        """delta in the window; nan outside it and where a grain cannot be."""
        def smooth(f):
            num, den = (gaussian_filter(np.where(free, g, 0.0), SMOOTH, mode=('constant', 'wrap'), truncate=4.0) for g in (f, np.ones(f.shape)))
            with np.errstate(invalid='ignore', divide='ignore'):
                return np.where(den > 1e-12, num / den, np.nan)
        num, den = smooth(counts.astype(float)), smooth(self.warped(counts))
        with np.errstate(invalid='ignore', divide='ignore'):
            delta = np.where(free & (den > 0), num / den - 1.0, np.nan)
        return np.where(self.mask, delta[self.box], np.nan)


def write_field(path, f, corner):
    """Text format `field 1` of persistence2D."""
    with open(path, 'w') as h:
        h.write(f'# format: field 1\n# nx: {f.shape[1]}\n# ny: {f.shape[0]}\n# pixel: {PIX}\n# x0: {float(corner[0])!r}\n# y0: {float(corner[1])!r}\n')
        for row in f:
            h.write(' '.join('nan' if not np.isfinite(v) else f'{v:.12g}' for v in row) + '\n')


def persistence(p2d, files, direction, work, dims=(0,)):
    """{file stem: {dim: array of rows (birth, death, persistence, x, y)}} of the finite bars of the fields."""
    work = Path(work, direction)
    work.mkdir(parents=True, exist_ok=True)
    (work / 'params.in').write_text(f'filtration: field\nfield_direction: {direction}\nfield_periodic: none\nfield_betti_levels: 100\nmin_persistence: 0.0\n'
                                    f'num_threads: 0\nbars_file: {work}/bars.csv\nbetti_file: {work}/betti.csv\nsummary_file: {work}/summary.csv\n')
    subprocess.run([str(p2d), str(work / 'params.in'), *map(str, files)], check=True, capture_output=True, text=True)
    lines = [l.rstrip('\n').split(',') for l in open(work / 'bars.csv') if not l.startswith('#')]
    col = {k: i for i, k in enumerate(lines[0])}
    out = {Path(f).stem: {d: [] for d in dims} for f in files}
    for r in lines[1:]:
        if int(r[col['essential']]) == 0 and int(r[col['dim']]) in dims:
            out[Path(r[col['file']]).stem][int(r[col['dim']])].append([float(r[col[k]]) for k in ('birth', 'death', 'persistence', 'x', 'y')])
    return {k: {d: np.array(v[d]).reshape(-1, 5) for d in dims} for k, v in out.items()}


# ------------------------------------------------------------------------------------------------ statistics
class Squares:
    """Counts of points in squares of side L wholly inside the window, on a grid of positions with step 1 d."""

    def __init__(self, mask, corner):
        self.mask, self.corner = mask, corner
        area, self.at = self.integral(mask), {}
        for L in SIDES:
            n, st = round(L / PIX), round(1 / PIX)
            J, I = np.meshgrid(np.arange(0, mask.shape[0] - n + 1, st), np.arange(0, mask.shape[1] - n + 1, st), indexing='ij')
            full = self.boxes(area, J, I, n) == n * n
            self.at[L] = J[full], I[full], n

    @staticmethod
    def integral(img):
        out = np.zeros((img.shape[0] + 1, img.shape[1] + 1))
        out[1:, 1:] = np.cumsum(np.cumsum(img.astype(float), 0), 1)
        return out

    @staticmethod
    def boxes(ii, J, I, n):
        return ii[J + n, I + n] - ii[J, I + n] - ii[J + n, I] + ii[J, I]

    def image(self, x, y):
        img = np.zeros(self.mask.shape)
        i, j = np.floor((x - self.corner[0]) / PIX).astype(int), np.round((y - self.corner[1]) / PIX - 0.5).astype(int)
        ok = (i >= 0) & (i < img.shape[1]) & (j >= 0) & (j < img.shape[0])
        ok[ok] = self.mask[j[ok], i[ok]]
        np.add.at(img, (j[ok], i[ok]), 1.0)
        return img

    def variance(self, img):
        """Variance over mean of the number of points per square, for every side."""
        ii, out = self.integral(img), []
        for L in SIDES:
            N = self.boxes(ii, *self.at[L])
            out.append(N.var(ddof=1) / N.mean() if len(N) >= 10 and N.mean() > 0 else np.nan)
        return np.array(out)


def number_variance(sq, images, rng):
    """v and v0 (Poisson, same intensity) of an arrangement, means over its runs."""
    lam = gaussian_filter(sum(images) / float(len(images)), 3.0 / PIX, mode='constant') * sq.mask
    v = np.array([sq.variance(im) for im in images])
    v0 = []
    for im in images:
        l1 = lam / lam.sum() * im.sum()
        v0.append(np.nanmean([sq.variance(rng.poisson(l1).astype(float)) for _ in range(NREAL)], axis=0))
    return v.mean(0), np.array(v0).mean(0)


def w2(X, Y):
    if len(X) == 0 or len(Y) == 0:
        Z = X if len(Y) == 0 else Y
        return float(np.sqrt((_diag(Z, np.inf) ** 2).sum())) if len(Z) else 0.0
    return float(np.sqrt(wasserstein(X, Y, q=2)))


def assignments(n, k):
    idx = np.array(list(itertools.combinations(range(n), k)))
    m = np.zeros((len(idx), n))
    m[np.arange(len(idx))[:, None], idx] = 1.0
    return m


def difference(z, q):
    """Mean of q over the arrangements labelled 1 minus the mean over the rest, for every labelling (rows of z)."""
    return z @ q / z.sum(1) - (1 - z) @ q / (1 - z).sum(1)


def between_within(z, D):
    """Mean distance between classes minus mean distance within classes, for every labelling."""
    w = 1 - z
    a, b = (np.einsum('mi,ij,mj->m', s, D, s) / 2 for s in (z, w))
    k, n = z.sum(1), z.shape[1]
    return (D.sum() / 2 - a - b) / (k * (n - k)) - (a + b) / (k * (k - 1) / 2 + (n - k) * (n - k - 1) / 2)


def exact_p(all_t, t, tail):
    tol = 1e-12 * np.abs(all_t).max()
    c = {'less': all_t <= t + tol, 'greater': all_t >= t - tol, 'two': np.abs(all_t) >= abs(t) - tol}[tail].sum()
    return int(c), c / len(all_t)


# ------------------------------------------------------------------------------------------------ the two uses of the script
def pooled_of(runs):
    counts, trapped = {}, {}
    for m in runs:
        counts[m['name']], trapped[m['name']] = run_counts(m)
    return counts, trapped, Pooled(sum(counts.values()), len(runs))


def tests(args, work):
    runs = list_runs(args.runs)
    if len(runs) != 100:
        raise SystemExit(f'{args.runs}: {len(runs)} runs, expected 100')
    counts, trapped, P = pooled_of(runs)
    used = [m for m in runs if m['index'] != '000']
    files = []
    for m in used:
        files.append(work / f'{m["name"]}.txt')
        write_field(files[-1], P.field(counts[m['name']], reachable(args.arrays, m['sha'])), P.corner)
    above = lambda b: {k: v[0][v[0][:, 2] > TAU] for k, v in b.items()}  # noqa: E731
    maxima, minima = (above(persistence(args.p2d, files, d, work)) for d in ('superlevel', 'sublevel'))
    arr = {}
    for m in used:
        arr.setdefault((m['sha'], m['cls']), []).append(m)
    keys = sorted(arr)                                        # the generator is consumed in the order of the sha256_body
    names = [[m['name'] for m in sorted(arr[k], key=lambda m: m['seed'])] for k in keys]
    st = np.array([k[1] == 'stealthy' for k in keys])
    sq, rng = Squares(P.mask, P.corner), np.random.default_rng(SEED)
    V = [number_variance(sq, [sq.image(*maxima[r][:, 3:5].T) for r in ns], rng) for ns in names]
    R = np.array([v / v0 for v, v0 in V])
    ell = np.log(R[:, [SIDES.index(L) for L in SIDES_TEST]]).mean(1)
    n_feat = np.array([np.mean([len(maxima[r]) for r in ns]) for ns in names])
    n_trap = np.array([np.mean([trapped[r] for r in ns]) for ns in names])
    D = np.zeros((len(keys),) * 2)
    for i, j in itertools.combinations(range(len(keys)), 2):
        D[i, j] = D[j, i] = np.mean([w2(minima[a][:, :2], minima[b][:, :2]) for a in names[i] for b in names[j]])
    z, obs = assignments(len(keys), int(st.sum())), st[None, :].astype(float)
    out = [f'# scripts/crossing_field/analyze.py: crossing field of the dense plume, {int(st.sum())} stealthy and {int((~st).sum())} fluid arrangements x 5 runs; '
           f'{len(z)} assignments of the class label', f'# features: finite H0 bars with persistence > {TAU}; kernel 0.25 a; window {K_WINDOW:g} sd, depth {Y0:g}-{Y1:g}',
           '# columns: class arrangement(sha256_body) features_per_run trapped_per_run ell']
    out += [f'arrangement {k[1]} {k[0][:8]} {n_feat[i]:.1f} {n_trap[i]:.1f} {ell[i]:.4f}' for i, k in enumerate(keys)]
    for label, all_t, t, tail, note in (
            ('arrangement_of_maxima', difference(z, ell), difference(obs, ell)[0], 'less', 'mean ell, stealthy - fluid; p one-sided (stealthy more uniform)'),
            ('diagram_distance', between_within(z, D), between_within(obs, D)[0], 'greater', 'mean W2 between classes - within classes; p one-sided'),
            ('number_of_maxima', difference(z, n_feat), difference(obs, n_feat)[0], 'two', 'features per run, stealthy - fluid; p two-sided')):
        c, p = exact_p(all_t, t, tail)
        out.append(f'test {label} T = {t:.6g} p = {c}/{len(z)} = {p:.4f}   # {note}')
    out += [f'mean {c} features_per_run {n_feat[s].mean():.1f} trapped_per_run {n_trap[s].mean():.2f} ell {ell[s].mean():.4f}' for c, s in (('stealthy', st), ('fluid', ~st))]
    out.append('# R(L) = v / v0, class means; L = ' + ' '.join(map(str, SIDES)))
    out += [f'R {c} ' + ' '.join(f'{x:.3f}' for x in R[s].mean(0)) for c, s in (('stealthy', st), ('fluid', ~st))]
    return out


def floor(args, work):
    """TAU from the difference fields: 10 pairs of seeds of the stealthy and of the fluid arr000 and 10 of the lattice."""
    runs = list_runs(args.runs)
    counts, _, P = pooled_of(runs)
    pairs = [list(itertools.combinations(sorted((m for m in runs if m['cls'] == c and m['index'] == '000'), key=lambda m: m['seed']), 2)) for c in ('stealthy', 'fluid')]
    lat = sorted(list_runs(args.lattice_runs), key=lambda m: m['seed'])
    pairs.append([(lat[2 * i], lat[2 * i + 1]) for i in range(len(lat) // 2)])
    counts.update({m['name']: run_counts(m)[0] for m in lat})
    fields, files = {}, []
    for a, b in itertools.chain(*pairs):
        for m in (a, b):
            if m['name'] not in fields:
                fields[m['name']] = P.field(counts[m['name']], reachable(args.arrays, m['sha']))
        files.append(work / f'diff{len(files):02d}.txt')
        write_field(files[-1], (fields[a['name']] - fields[b['name']]) / np.sqrt(2), P.corner)
    out, taus = [f'# noise floor: persistence exceeded by at most one bar per field on average in {len(files)} difference fields', '# columns: direction dim tau'], []
    for d in ('superlevel', 'sublevel'):
        bars = persistence(args.p2d, files, d, work, dims=(0, 1))
        for dim in (0, 1):
            taus.append(np.sort(np.concatenate([v[dim][:, 2] for v in bars.values()]))[::-1][len(files)])
            out.append(f'{d} {dim} {taus[-1]:.5f}')
    return out + [f'tau {max(taus):.5f}']


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--runs', default=hgpaths.RUNS / 'ex_hpt', type=Path)
    ap.add_argument('--lattice-runs', default=hgpaths.RUNS / 'ex_tri_hpt', type=Path)
    ap.add_argument('--arrays', default=hgpaths.RUNS / 'arrays', type=Path)
    ap.add_argument('--p2d', default=hgpaths.P2D, type=Path)
    ap.add_argument('--output', type=Path)
    ap.add_argument('--work', type=Path, help='directory of the field files (default: a temporary one)')
    ap.add_argument('--floor', action='store_true')
    args = ap.parse_args()
    hgpaths.require(args.p2d, 'persistence2D (scripts/setup_external.sh persistence2D)')
    with tempfile.TemporaryDirectory() as tmp:
        work = args.work or Path(tmp)
        work.mkdir(parents=True, exist_ok=True)
        text = '\n'.join((floor if args.floor else tests)(args, work.resolve())) + '\n'
    output = args.output or hgpaths.DATA / 'crossing_field' / ('noise_floor.txt' if args.floor else 'tests.txt')
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(text)
    sys.stdout.write(text)


if __name__ == '__main__':
    main()
