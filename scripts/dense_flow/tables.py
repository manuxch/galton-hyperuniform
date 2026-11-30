#!/usr/bin/env python3
"""Tables of the dense-flow summary: every arrangement run at d' = 1.2 in B1C, T3, T4, T5, T6, T7 and T8, with its structure (block,
tri_share) and its pile share and T_inf at the feed rates it was run with; then the class means with t 95 % intervals.

    tables.py [--jobs N] [--output-dir DIR]

Reads the runs of runs/<stage>_results (HG_RUNS) and the arrangements of runs/arrays/t8; writes, by default into data/dense_flow:

  arrangements.dat  one row per (arrangement, feed rate): stage class arrangement feed_rate pile T_inf block tri_share
  classes.dat       class means [t 95 % half-width over arrangements]

Structure: B1C to T6 from data/hp3/covariates.txt (computed there with the same code); T7 and T8 computed here from runs/arrays/t8
(arrangements 030-077 are the T7 files). Runs: stealthy from B1C, T7 and T8; fluid from B1C and T7; tlo from T6, T7 and T8; the rest
from their own stage.
"""
import argparse
import importlib.util
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
sys.path.insert(0, str(ROOT / 'scripts' / 'b1'))
sys.path.insert(0, str(ROOT / 'scripts' / 'local'))
from hgpaths import DATA, RUNS  # noqa: E402
import flow  # noqa: E402

STAGES = {'B1C': 'b1c', 'T3': 't3', 'T4': 't4', 'T5': 't5', 'T6': 't6', 'T7': 't7', 'T8': 't8'}
RATES = (0.01, 0.03)
# Display order: from the fluid towards the stealthy, then the controls of T4.
ORDER = ('bhi', 'thi', 'fluid', 'sep', 'blo', 'tlo', 'tnr', 'stealthy', 'lr20', 'lr5', 'lr2.5')
T8NAMES = {'stealthy': 'stealthy-chi0.3', 'fluid': 'fluid', 'tlo': 'fluid-tlo', 'tnr': 'fluid-tnr'}


def struct_one(path):
    import descriptors
    spec = importlib.util.spec_from_file_location('t6_structure', ROOT / 'scripts' / 't6' / 'structure.py')
    t6s = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(t6s)
    return descriptors.describe(Path(path))['block'], t6s.triplets(str(path))[1]


def ci(v):
    from scipy import stats
    v = np.asarray(v)
    return v.mean(), stats.t.ppf(0.975, len(v) - 1) * v.std(ddof=1) / np.sqrt(len(v))


def write_arrangements(path, jobs, arrays):
    struct = {}
    for line in open(DATA / 'hp3' / 'covariates.txt'):
        if line.startswith('#'):
            continue
        s, c, i, b, t = line.split()
        if s != 'B1':
            struct[s, c, int(i)] = (float(b), float(t))
    files = {(c, i): arrays / c / f'{T8NAMES[c]}_rho0.2_arr{i:03d}.obs' for c in T8NAMES for i in range(30, 126)}
    with ProcessPoolExecutor(jobs) as ex:
        t78 = dict(zip(files, ex.map(struct_one, files.values())))
    rows = []
    for stage, d in STAGES.items():
        runs = [r for r in flow.load([RUNS / f'{d}_results' / d / 'runs'], True) if r['d'] == 1.2 and r['rate'] in RATES]
        for r in runs:
            key = (stage, r['cls'], r['idx'])
            sb = t78[r['cls'], r['idx']] if stage in ('T7', 'T8') else struct[key]
            rows.append((stage, r['cls'], r['idx'], r['rate'], r['pile'], r['T_inf'], *sb))
    rows.sort(key=lambda x: (ORDER.index(x[1]), x[0], x[2], x[3]))
    lines = ["# Dense flow at d' = 1.2, one run per (arrangement, feed rate): stage class arrangement feed_rate pile T_inf block tri_share"]
    lines += [f'{s} {c} {i:03d} {f:g} {p:.5f} {t:.5f} {b:.5f} {tr:.5f}' for s, c, i, f, p, t, b, tr in rows]
    path.write_text('\n'.join(lines) + '\n')


def write_classes(arrangements, path):
    rows = [l.split() for l in open(arrangements) if not l.startswith('#')]
    out = ['# Class means at d\' = 1.2 [t 95 % half-width over arrangements]: class n_arrangements stages block tri_share '
           'pile_0.01 pile_0.03 T_inf_0.01 T_inf_0.03 (nan: not run at that feed rate)']
    for c in ORDER:
        rc = [r for r in rows if r[1] == c]
        arr = {(r[0], r[2]): (float(r[6]), float(r[7])) for r in rc}
        stages = ','.join(sorted({r[0] for r in rc}, key=list(STAGES).index))
        cells = []
        for k in (0, 1):
            m, h = ci([v[k] for v in arr.values()])
            cells.append(f'{m:.4f}[{h:.4f}]')
        for key in (4, 5):
            for f in RATES:
                v = [float(r[key]) for r in rc if float(r[3]) == f]
                cells.append(f'{ci(v)[0]:.4f}[{ci(v)[1]:.4f}]' if len(v) > 1 else 'nan')
        out.append(f'{c} {len(arr)} {stages} ' + ' '.join(cells))
    path.write_text('\n'.join(out) + '\n')
    print('\n'.join(out))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--jobs', type=int, default=4, help='processes for the structure of the arrangements of T7 and T8')
    ap.add_argument('--arrays', type=Path, default=RUNS / 'arrays' / 't8', help='arrangements of T7 and T8')
    ap.add_argument('--output-dir', type=Path, default=DATA / 'dense_flow')
    ap.add_argument('--classes-only', action='store_true', help='rewrite classes.dat from an existing arrangements.dat')
    a = ap.parse_args()
    a.output_dir.mkdir(parents=True, exist_ok=True)
    if not a.classes_only:
        write_arrangements(a.output_dir / 'arrangements.dat', a.jobs, a.arrays)
    write_classes(a.output_dir / 'arrangements.dat', a.output_dir / 'classes.dat')


if __name__ == '__main__':
    main()
