#!/usr/bin/env python3
"""Compare the g(r) of two classes of obstacle arrangements in 0.1 a shells (stage T8 design).

    gr_compare.py 'A_GLOB' 'B_GLOB' [--jobs N]

g(r) per arrangement from bin/array_stats (through scripts/t3/structure.py, reference units, r in units of a up to 3 a). For each
0.1 a shell: the difference of the class means of g and its z from the spread over arrangements; last line chi^2 per shell (about 1
when the classes share g(r) within the noise).
"""
import argparse
import glob
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
from hgpaths import BIN  # noqa: E402
sys.path.insert(0, str(ROOT / 'scripts' / 't3'))
import structure as t3s  # noqa: E402


def one(f):
    s = t3s.one(str(BIN / 'array_stats'), f, 1.2)
    return s['r'], s['g']


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('a')
    ap.add_argument('b')
    ap.add_argument('--jobs', type=int, default=6)
    o = ap.parse_args()
    with ProcessPoolExecutor(o.jobs) as ex:
        A = list(ex.map(one, sorted(glob.glob(o.a))))
        B = list(ex.map(one, sorted(glob.glob(o.b))))
    r = A[0][0]
    ga, gb = np.array([g for _, g in A]), np.array([g for _, g in B])
    zs = []
    for lo in np.arange(0.3, 2.95, 0.1):
        m = (r >= lo - 1e-9) & (r < lo + 0.1 - 1e-9)
        x, y = ga[:, m].mean(1), gb[:, m].mean(1)
        d = x.mean() - y.mean()
        z = d / np.sqrt(x.var(ddof=1) / len(x) + y.var(ddof=1) / len(y))
        zs.append(z)
        print(f'r/a {lo:.1f}-{lo + 0.1:.1f}: g_a {x.mean():.4f} g_b {y.mean():.4f} diff {d:+.4f} z {z:+.1f}')
    print(f'n {len(A)} {len(B)}, chi2 per shell {np.mean(np.square(zs)):.2f}')


if __name__ == '__main__':
    main()
