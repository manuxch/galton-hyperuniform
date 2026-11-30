#!/usr/bin/env python3
"""Cross-check of alpha_persistence.py against GUDHI. Needs the gudhi package (pip, see README).

    gudhi_crosscheck.py [--arrays DIR] [--output FILE]

Point sets: uniform random sets of several sizes and, with --arrays, every .obs file under DIR, both
as they are and replicated at x -/+ Lx (the periodic input of alpha_persistence.py). For each set:

  H0, H1   our persistence() against gudhi.AlphaComplex (filtration values are squared radii, so
           their square root is compared): same number of finite points, largest difference of the
           sorted deaths (H0) and of the (death, birth)-sorted pairs (H1), and the exact bottleneck
           distance between the H1 diagrams.
  W_2      with --arrays, lattice_w2() of the window diagrams of one() against gudhi.hera's
           Wasserstein distance (order 2, L-infinity ground metric, relative error 1e-6) to the
           lattice diagram written out point by point; and wasserstein() against hera on random
           small diagram pairs.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

try:
    import gudhi
    import gudhi.hera
except ImportError:  # the module is only needed to run the check, not for --help
    gudhi = None

sys.path.insert(0, str(Path(__file__).resolve().parent))
import alpha_persistence as ap  # noqa: E402


def gudhi_diagrams(P):
    st = gudhi.AlphaComplex(points=P, precision='exact').create_simplex_tree()
    st.persistence(min_persistence=0)
    h0 = np.sqrt(st.persistence_intervals_in_dimension(0))
    h1 = np.sqrt(st.persistence_intervals_in_dimension(1))
    return np.sort(h0[np.isfinite(h0[:, 1]), 1]), h1


def by_death(h):
    """Sorted by (death, birth) rounded to 1e-9: copies of one feature in the replicated set differ
    in the last bits, which would otherwise interleave them differently."""
    r = np.round(h, 9)
    return h[np.lexsort((r[:, 0], r[:, 1]))]


def compare(name, P):
    h0, h1, _ = ap.persistence(P)
    g0, g1 = gudhi_diagrams(P)
    ours1 = h1[:, :2][h1[:, 1] > h1[:, 0]]
    g1 = g1[g1[:, 1] > g1[:, 0]]
    d0 = np.abs(np.sort(h0[:, 0]) - g0).max() if len(g0) == len(h0) else np.inf
    d1 = np.abs(by_death(ours1) - by_death(g1)).max() if len(g1) == len(ours1) else np.inf
    bn = gudhi.bottleneck_distance(ours1, g1)
    return f'{name} {len(P)} {len(h0)} {len(g0)} {len(ours1)} {len(g1)} {d0:.3g} {d1:.3g} {bn:.3g}', max(d0, d1, bn)


def window_w2(path):
    h, P = ap.read_obs(path)
    Lx, Ly, N, margin = float(h['Lx']), float(h['Ly']), len(P), 3.0
    h0, h1 = ap.periodic_persistence(P, Lx)
    w1 = h1[(h1[:, 3] >= margin) & (h1[:, 3] <= Ly - margin), :2]
    w0 = h0[(h0[:, 2] >= margin) & (h0[:, 2] <= Ly - margin)]
    w0 = np.column_stack([np.zeros(len(w0)), w0[:, 0]])
    rho = N / (Lx * Ly)
    n = rho * Lx * (Ly - 2 * margin)
    x0, x1 = ap.lattice_points(rho)
    out = []
    for D, x, k in ((w0, x0, round(n)), (w1, x1, round(2 * n))):
        ours = np.sqrt(ap.lattice_w2(D, x, k))
        hera = gudhi.hera.wasserstein_distance(D, np.tile(x, (k, 1)), order=2, internal_p=np.inf, delta=1e-6)
        out.append((ours, hera))
    return h['class'], out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--arrays')
    p.add_argument('--output')
    args = p.parse_args()
    if gudhi is None:
        raise SystemExit('gudhi_crosscheck.py needs the gudhi Python module (pip install gudhi==3.13.0)')
    rng = np.random.default_rng(11)
    lines = [f'# gudhi_crosscheck.py: alpha_persistence.py against GUDHI {gudhi.__version__} (AlphaComplex, exact)',
             '# diagrams; lengths in d; diff = largest difference of sorted values; bottleneck on H1',
             '# columns: set points h0_ours h0_gudhi h1_ours h1_gudhi diff_h0 diff_h1 bottleneck_h1']
    worst = 0.0
    for n in (30, 200, 1500, 5000):
        for s in range(3):
            row, w = compare(f'uniform_n{n}_s{s}', rng.uniform(0, 1, (n, 2)) * np.sqrt(n))
            lines.append(row)
            worst = max(worst, w)
    files, seen = [], set()
    for f in sorted(Path(args.arrays).rglob('*.obs')) if args.arrays else []:
        sha = ap.read_obs(f)[0]['sha256_body']
        if sha not in seen:
            seen.add(sha)
            files.append(f)
    for f in files:
        h, P = ap.read_obs(f)
        Lx = float(h['Lx'])
        for tag, Q in (('', P), ('_x3', np.vstack([P + [-Lx, 0], P, P + [Lx, 0]]))):
            row, w = compare(f'{h["class"]}_{h["sha256_body"][:12]}{tag}', Q)
            lines.append(row)
            worst = max(worst, w)
    lines.append(f'# largest difference over all sets: {worst:.3g}')
    wl = ['# W_2 to the lattice diagram, window [margin = 3, Ly - 3]: lattice_w2 against gudhi.hera '
          '(order 2, internal_p inf, delta 1e-6)',
          '# columns: arrangement class W2_h0_ours W2_h0_hera W2_h1_ours W2_h1_hera rel_diff_max']
    wworst = 0.0
    for f in files:
        cls, ((a0, b0), (a1, b1)) = window_w2(f)
        rel = max(abs(a0 - b0) / b0, abs(a1 - b1) / b1)
        wworst = max(wworst, rel)
        wl.append(f'{f.stem} {cls} {a0:.8g} {b0:.8g} {a1:.8g} {b1:.8g} {rel:.2g}')
    pairs = 0.0
    for k in range(200):
        X = np.sort(rng.uniform(0, 3, (int(rng.integers(0, 30)), 2)), axis=1)
        Y = np.sort(rng.uniform(0, 3, (int(rng.integers(1, 30)), 2)), axis=1)
        a = np.sqrt(ap.wasserstein(X, Y))
        b = gudhi.hera.wasserstein_distance(X, Y, order=2, internal_p=np.inf, delta=1e-6)
        pairs = max(pairs, abs(a - b) / max(b, 1e-12))
    wl.append(f'# largest relative difference: lattice_w2 {wworst:.2g} on {len(files)} arrangements; '
              f'wasserstein() {pairs:.2g} on 200 random diagram pairs')
    text = '\n'.join(lines + wl) + '\n'
    if args.output:
        Path(args.output).write_text(text)
    sys.stdout.write(text)


if __name__ == '__main__':
    main()
