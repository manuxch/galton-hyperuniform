#!/usr/bin/env python3
"""Structure of the T6 arrangements: the T5 descriptors plus the triplet count, per class.

    structure.py --class LABEL 'GLOB[,GLOB...]' [--class ...] [--output FILE] [--jobs N]

Per arrangement, at d' = 1.2 (reference units): the descriptors of scripts/t5/structure.py (block, traps, sec, nn15, narrow, g(r), low-k
S(k)) and
  tri        obstacles, other than its two holders, whose free gap to a holder is below d' (a third obstacle that joins the trap to a
             larger impassable group), per trap: the count of src/trap_bias.hpp (--triplet);
  tri_share  share of traps with at least one such obstacle.
Holders of a trap: the obstacles in contact with a grain resting at its site (distance R + d'/2).
"""
import argparse
import glob
import importlib.util
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
from hgpaths import BIN  # noqa: E402
sys.path.insert(0, str(ROOT / 'scripts' / 't3'))
sys.path.insert(0, str(ROOT / 'scripts' / 'b1'))
_spec = importlib.util.spec_from_file_location('t5_structure', ROOT / 'scripts' / 't5' / 'structure.py')   # three scripts share the name
t5s = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(t5s)
from secondary_traps import read_points  # noqa: E402
from trap_topology import sites  # noqa: E402

D, R = 1.2, 0.2
KEYS = t5s.KEYS + ('tri', 'tri_share')


def triplets(path):
    s, lx, _ = sites(str(BIN / 'array_stats'), path, [D])
    s = s[D]
    p, lx = read_points(path)
    tree = cKDTree(np.column_stack([p[:, 0] % lx, p[:, 1]]), boxsize=[lx, 1e9])
    counts = []
    for gx, gy in s:
        d, k = tree.query([gx % lx, gy], k=2)
        if not np.all(np.abs(d - (R + D / 2)) < 1e-4):
            raise ValueError(f'{path}: trap site ({gx}, {gy}) not held by two obstacles at contact: {d}')
        third = set()
        for h in k:
            third |= set(tree.query_ball_point(tree.data[h], 2 * R + D - 1e-9))
        counts.append(len(third - set(k)))
    c = np.array(counts)
    return c.mean(), np.mean(c > 0)


def one(path):
    r = t5s.one(path)
    r['tri'], r['tri_share'] = triplets(path)
    return r


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--class', dest='classes', nargs=2, action='append', metavar=('LABEL', 'GLOB'), required=True)
    ap.add_argument('--output')
    ap.add_argument('--jobs', type=int, default=12)
    a = ap.parse_args()
    files = {lab: sorted({f for g in pat.split(',') for f in glob.glob(g)}) for lab, pat in a.classes}
    allf = [f for fs in files.values() for f in fs]
    with ProcessPoolExecutor(a.jobs) as ex:
        res = dict(zip(allf, ex.map(one, allf)))
    lines = ["# T6 structure at d' = 1.2 (reference units), per class: n, then mean[sd] of " + ', '.join(KEYS) + ', S(k a < 1)',
             '# columns: class n ' + ' '.join(KEYS) + ' S_low']
    for lab, fs in files.items():
        rs = [res[f] for f in fs]
        cells = []
        for k in KEYS + ('s_low',):
            v = np.array([r[k] for r in rs])
            cells.append(f'{v.mean():.4f}[{v.std(ddof=1) if len(v) > 1 else 0:.4f}]')
        lines.append(f'{lab} {len(rs)} ' + ' '.join(cells))
    labels = list(files)
    gm = {k: np.mean([res[f]['g'] for f in files[k]], axis=0) for k in labels}
    mask = res[allf[0]]['r'] > 0.3
    lines += ['# rms over r < 3 a of the difference of the class-mean g(r): row minus column', '# ' + ' '.join(labels)]
    for k in labels:
        lines.append(k + ' ' + ' '.join(f'{np.sqrt(np.mean((gm[k][mask] - gm[j][mask]) ** 2)):.4f}' for j in labels))
    text = '\n'.join(lines) + '\n'
    if a.output:
        Path(a.output).write_text(text)
    print(text, end='')


if __name__ == '__main__':
    main()
