#!/usr/bin/env python3
"""Structure of the T5 arrangements: the local descriptors of scripts/local, g(r) and low-k S(k), per class.

    structure.py --class LABEL 'GLOB[,GLOB...]' [--class ...] [--reference fluid] [--output FILE] [--jobs N]

Per arrangement, at d' = 1.2 (reference units): block (passages a trapped grain closes, per trap), traps per area, secondary traps per
trap, share of traps with another within 1.5 d', narrow passages per obstacle (scripts/local/descriptors.py), and g(r) up to 3 a and the
mean S(k) for k a < 1 (scripts/t3/structure.py). Per class: means and between-arrangement sd; then the rms over r of the class-mean g(r)
minus that of every other class.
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
sys.path.insert(0, str(ROOT / 'scripts' / 'local'))
sys.path.insert(0, str(ROOT / 'scripts' / 't3'))
import descriptors  # noqa: E402
import structure as t3s  # noqa: E402

KEYS = ('block', 'traps', 'sec', 'nn15', 'narrow')


def one(path):
    d = descriptors.describe(Path(path))
    s = t3s.one(str(BIN / 'array_stats'), path, 1.2)
    return {**{k: d[k] for k in KEYS}, 'g': s['g'], 'r': s['r'], 's_low': s['s_low']}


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
    lines = ["# T5 structure at d' = 1.2 (reference units), per class: n, then mean[sd] of " + ', '.join(KEYS) + ', S(k a < 1)',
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
