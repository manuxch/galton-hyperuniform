#!/usr/bin/env python3
"""Rescale obstacle files so that a grain of diameter d' becomes the unit grain (stage S1).

    rescale_arrays.py --out DIR --size 0.8 1.2 1.8 FILE.obs [FILE.obs ...]

Without grain-grain interaction, a grain of diameter d' in an arrangement (a, R, Lx, Ly) is the same
problem as a grain of diameter 1 in the arrangement divided by d' (time in units of sqrt(d'/g)). For
every size d' and every input file this writes DIR/d<size>/<name>_d<size>.obs with every length divided
by d': coordinates, Lx, Ly, R, d_min and lattice_constant. rho_O follows from N / (Lx Ly), and the body
checksum is recomputed. Provenance goes in two new header keys, `rescaled_from` (sha256_body of the
source) and `grain_diameter` (d'); the simulator verifies the new file like any other. The scale-1 file
(d' = 1) is the original and is not written.

    rescale_arrays.py --selftest
"""
import argparse
import hashlib
import math
import sys
import tempfile
from pathlib import Path

LENGTH_KEYS = ('Lx', 'Ly', 'R', 'd_min', 'lattice_constant')


def read_obs(path):
    head, body = [], []
    for line in Path(path).read_text().splitlines():
        (head if line.startswith('#') else body).append(line)
    return head, body


def header_value(head, key):
    for line in head:
        if line.startswith('#') and ':' in line:
            k, v = line[1:].split(':', 1)
            if k.strip() == key:
                return v.strip()
    return None


def rescale(path, d):
    """Return the text of the file `path` for a grain of diameter d."""
    head, body = read_obs(path)
    s = 1.0 / d
    pts = []
    for line in body:
        if line.strip():
            x, y = line.split()
            pts.append((float(x) * s, float(y) * s))
    lx, ly = float(header_value(head, 'Lx')) * s, float(header_value(head, 'Ly')) * s
    # coordinates stay inside [0, Lx) x [0, Ly): rounding can only push a point onto the upper edge
    pts = [(0.0 if x >= lx else x, 0.0 if y >= ly else y) for x, y in pts]
    body_text = ''.join(f'{x!r} {y!r}\n' for x, y in pts)
    digest = hashlib.sha256(body_text.encode()).hexdigest()
    out = []
    for line in head:
        k = line[1:].split(':', 1)[0].strip() if ':' in line else None
        v = line[1:].split(':', 1)[1].strip() if ':' in line else None
        if k in LENGTH_KEYS:
            line = f'# {k}: {float(v) * s!r}'
        elif k == 'rho_O':
            line = f'# rho_O: {len(pts) / (lx * ly)!r}'
        elif k == 'sha256_body':
            line = f'# sha256_body: {digest}'
        out.append(line)
    src = header_value(head, 'sha256_body')
    # new keys go before the free comment lines that close the header, i.e. after the last `key: value` line
    out.insert(len(out) - 0, f'# rescaled_from: {src}')
    out.insert(len(out), f'# grain_diameter: {d!r}')
    return '\n'.join(out) + '\n' + body_text


def selftest():
    import subprocess
    ok = True

    def check(c, what):
        nonlocal ok
        print(('  ok   ' if c else '  FAIL ') + what)
        ok = ok and c
    with tempfile.TemporaryDirectory() as t:
        src = Path(t) / 'a.obs'
        pts = [(1.0, 1.0), (3.0, 1.0), (2.0, 2.7320508075688772)]
        body = ''.join(f'{x!r} {y!r}\n' for x, y in pts)
        src.write_text('# format: 1\n# generator: test\n# generator_version: 0\n# mode: continuum\n# class: fluid\n# Lx: 4.0\n# Ly: 4.0\n'
                       '# boundary: periodic_x\n# n_obstacles: 3\n# rho_O: 0.1875\n# R: 0.2\n# d_min: 2.0\n# seed: 1\n'
                       f'# created: 2026-11-12\n# sha256_body: {hashlib.sha256(body.encode()).hexdigest()}\n# columns: x y\n' + body)
        txt = rescale(src, 2.0)
        head = [l for l in txt.splitlines() if l.startswith('#')]
        check(header_value(head, 'Lx') == '2.0' and header_value(head, 'R') == '0.1' and header_value(head, 'd_min') == '1.0',
              'lengths divided by d')
        check(abs(float(header_value(head, 'rho_O')) - 3 / 4.0) < 1e-12, 'rho_O = N / (Lx Ly) in the new units')
        check(header_value(head, 'rescaled_from') == hashlib.sha256(body.encode()).hexdigest() and header_value(head, 'grain_diameter') == '2.0',
              'provenance keys')
        body2 = txt[txt.index('\n', txt.rindex('\n#') + 1) + 1:]
        check(hashlib.sha256(body2.encode()).hexdigest() == header_value(head, 'sha256_body'), 'checksum of the new body')
        check(float(body2.split()[0]) == 0.5, 'coordinates divided by d')
        # d = 1 is the identity on lengths
        check(header_value([l for l in rescale(src, 1.0).splitlines() if l.startswith('#')], 'Lx') == '4.0', 'd = 1 keeps the lengths')
    print('selftest ok' if ok else 'selftest FAILED')
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('files', nargs='*')
    ap.add_argument('--size', nargs='+', type=float)
    ap.add_argument('--out')
    ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()
    if a.selftest:
        sys.exit(selftest())
    if not (a.files and a.size and a.out):
        ap.error('need FILE, --size and --out')
    for d in a.size:
        tag = f'{d:g}'
        for f in a.files:
            p = Path(f)
            dest = Path(a.out) / f'd{tag}'
            dest.mkdir(parents=True, exist_ok=True)
            (dest / f'{p.stem}_d{tag}.obs').write_text(rescale(p, d))
    print(f'{len(a.files) * len(a.size)} files in {a.out}')


if __name__ == '__main__':
    main()
