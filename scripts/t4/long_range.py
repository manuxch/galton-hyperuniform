#!/usr/bin/env python3
"""Long-range density noise on a stealthy arrangement: the stealthy local structure without its hyperuniformity (stage T4).

    long_range.py --lambda-a L --s-target S --seed N IN.obs OUT.obs
    long_range.py --selftest

Every point is displaced by a smooth random field u(x) on the torus Lx x Ly, the sum of the longitudinal Fourier modes with wavelength
above L mean spacings (0 < |k| < k_c = 2 pi / (L a)), each with a random phase and amplitude |u_k| = sqrt(S / N) / |k|. To first order in
the displacement the density mode k changes by -i N k.u_k, so the structure factor gains S at every k below k_c (S(k) of the stealthy
pattern is 0 there): the pattern keeps its arrangement at scales below L a, deformed by a strain of order k_c sqrt(S / (4 pi rho)), and
gets the long-wavelength fluctuations of a fluid with S(0) = S. Pairs that end closer than 2R (rare at the strains used) are pushed apart
symmetrically along their axis until none is. The result is of class perturbed, with the provenance in perturbed_from, lr_lambda_a,
lr_s_target, lr_strain_rms and lr_max_displacement.
"""
import argparse
import hashlib
import math
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree


def read_obs(path):
    head, pts = [], []
    for line in Path(path).read_text().splitlines():
        if line.startswith('#'):
            head.append(line)
        elif line.strip():
            pts.append([float(v) for v in line.split()])
    return head, np.array(pts)


def value(head, key):
    for line in head:
        if ':' in line and line[1:].split(':', 1)[0].strip() == key:
            return line[1:].split(':', 1)[1].strip()
    return None


def field(pts, lx, ly, kc, s_target, rng):
    """Displacement and its rms strain at the points: longitudinal modes with 0 < |k| < kc, half plane."""
    n = len(pts)
    mx = int(math.floor(kc * lx / (2 * math.pi)))
    my = int(math.floor(kc * ly / (2 * math.pi)))
    u = np.zeros_like(pts)
    strain2 = 0.0
    for i in range(-mx, mx + 1):
        for j in range(0, my + 1):
            if j == 0 and i <= 0:
                continue  # half plane: (i, j) and (-i, -j) are the same real mode
            kx, ky = 2 * math.pi * i / lx, 2 * math.pi * j / ly
            k = math.hypot(kx, ky)
            if not 0 < k < kc:
                continue
            amp = math.sqrt(s_target / n) / k
            phase = rng.uniform(0, 2 * math.pi)
            c = 2 * amp * np.cos(kx * pts[:, 0] + ky * pts[:, 1] + phase)
            u[:, 0] += c * kx / k
            u[:, 1] += c * ky / k
            strain2 += 2 * (amp * k) ** 2
    return u, math.sqrt(strain2)


def separate(pts, lx, ly, core):
    """Push pairs closer than core apart, symmetrically, until none is (minimum image on the torus)."""
    moved = 0
    for _ in range(100):
        tree = cKDTree(pts, boxsize=[lx, ly])
        pairs = tree.query_pairs(core, output_type='ndarray')
        if len(pairs) == 0:
            return pts, moved
        for i, j in pairs:
            d = pts[j] - pts[i]
            d -= np.array([lx, ly]) * np.round(d / np.array([lx, ly]))
            r = math.hypot(*d)
            push = 0.5 * (core * (1 + 1e-6) - r) / max(r, 1e-12)
            pts[i] -= push * d
            pts[j] += push * d
            moved += 1
        pts[:, 0] %= lx
        pts[:, 1] %= ly
    raise RuntimeError('could not remove the overlaps')


def perturb(path, lam_a, s_target, seed):
    head, pts = read_obs(path)
    lx, ly, r = float(value(head, 'Lx')), float(value(head, 'Ly')), float(value(head, 'R'))
    n = len(pts)
    a = math.sqrt(lx * ly / n)
    kc = 2 * math.pi / (lam_a * a)
    rng = np.random.default_rng(seed)
    u, strain = field(pts, lx, ly, kc, s_target, rng)
    new = pts + u
    new[:, 0] %= lx
    new[:, 1] %= ly
    new, moved = separate(new, lx, ly, 2 * r * (1 + 1e-7))
    new = np.where(new >= np.array([lx, ly]), 0.0, new)
    body = ''.join(f'{float(x)!r} {float(y)!r}\n' for x, y in new)
    tree = cKDTree(new, boxsize=[lx, 1e12])   # periodic in x only, as the file declares
    dmin = tree.query(new, k=2)[0][:, 1].min()
    keep = {'format', 'generator', 'generator_version', 'mode', 'Lx', 'Ly', 'boundary', 'n_obstacles', 'rho_O', 'R', 'created', 'columns'}
    out = []
    for line in head:
        k = line[1:].split(':', 1)[0].strip() if ':' in line else None
        if k in keep:
            if k == 'generator':
                line = '# generator: hyperGalton2D scripts/t4/long_range.py'
            elif k == 'generator_version':
                line = '# generator_version: 1'
            out.append(line)
    out.insert(4, '# class: perturbed')
    out += [f'# d_min: {float(dmin)!r}', f'# seed: {seed}', f'# sha256_body: {hashlib.sha256(body.encode()).hexdigest()}',
            f'# perturbed_from: {value(head, "sha256_body")}', f'# lr_lambda_a: {lam_a!r}', f'# lr_s_target: {s_target!r}',
            f'# lr_strain_rms: {strain:.6g}', f'# lr_max_displacement: {np.abs(u).max():.6g}', f'# lr_pairs_separated: {moved}',
            f'# notes: stealthy {value(head, "sha256_body")[:16]} displaced by a random longitudinal field of wavelengths above '
            f'{lam_a:g} a, S(k) + {s_target:g} below k_c (scripts/t4/long_range.py)']
    # columns must stay a header key; keep the order of the format loosely (the reader takes keys in any order)
    return '\n'.join(out) + '\n' + body, strain, np.abs(u).max(), moved


def selftest():
    import tempfile
    rng = np.random.default_rng(1)
    lx, ly, n = 60.0, 40.0, 400
    # a jittered lattice as a stand-in (S(k) small at small k)
    g = np.array([[(i + 0.5) * lx / 20, (j + 0.5) * ly / 20] for i in range(20) for j in range(20)]) + rng.normal(0, 0.05, (n, 2))
    g %= [lx, ly]
    body = ''.join(f'{float(x)!r} {float(y)!r}\n' for x, y in g)
    head = ('# format: 1\n# generator: test\n# generator_version: 0\n# mode: continuum\n# class: stealthy\n# Lx: 60.0\n# Ly: 40.0\n'
            '# boundary: periodic_x\n# n_obstacles: 400\n# rho_O: 0.16666666666666666\n# R: 0.2\n# d_min: 1.0\n# seed: 1\n'
            f'# created: 2026-11-17\n# sha256_body: {hashlib.sha256(body.encode()).hexdigest()}\n# columns: x y\n')
    with tempfile.TemporaryDirectory() as t:
        src = Path(t) / 'a.obs'
        src.write_text(head + body)
        txt, strain, umax, _ = perturb(src, 5.0, 0.05, 3)
        h, p = read_obs_text(txt)
        # S(k) of the displaced pattern below k_c, over the allowed modes, against the target plus the original
        a = math.sqrt(lx * ly / n)
        kc = 2 * math.pi / (5.0 * a)
        gain = []
        for i in range(-3, 4):
            for j in range(0, 3):
                kx, ky = 2 * math.pi * i / lx, 2 * math.pi * j / ly
                k = math.hypot(kx, ky)
                if (j == 0 and i <= 0) or not 0 < k < kc:
                    continue
                s_new = abs(np.exp(-1j * (p @ [kx, ky])).sum()) ** 2 / n
                s_old = abs(np.exp(-1j * (g @ [kx, ky])).sum()) ** 2 / n
                gain.append(s_new - s_old)
        ok = abs(np.mean(gain) - 0.05) < 0.02 and value(h, 'class') == 'perturbed' and len(p) == n
        print('selftest', 'passed' if ok else 'FAILED', f'(mean gain {np.mean(gain):.4f} over {len(gain)} modes, target 0.05)')
        return 0 if ok else 1


def read_obs_text(txt):
    head = [l for l in txt.splitlines() if l.startswith('#')]
    pts = np.array([[float(v) for v in l.split()] for l in txt.splitlines() if l.strip() and not l.startswith('#')])
    return head, pts


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--lambda-a', type=float)
    ap.add_argument('--s-target', type=float)
    ap.add_argument('--seed', type=int)
    ap.add_argument('--selftest', action='store_true')
    ap.add_argument('files', nargs='*')
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    if len(a.files) != 2 or a.lambda_a is None or a.s_target is None or a.seed is None:
        ap.error('need --lambda-a, --s-target, --seed, IN.obs and OUT.obs')
    txt, strain, umax, moved = perturb(a.files[0], a.lambda_a, a.s_target, a.seed)
    Path(a.files[1]).write_text(txt)
    print(f'{a.files[1]}: strain rms {strain:.4f}, max displacement {umax:.3f}, pairs separated {moved}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
