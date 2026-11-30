#!/usr/bin/env python3
"""Tables of the matched-fluid control: structure of the stealthy patterns and of their matched fluids.

    tables.py STEALTHY_DIR FLUID_DIR [--output-dir DIR]

Reads every *.stats file of each directory (array_stats, with the same --grain list; scripts/fluid_control/make_arrays.sh writes
them) and writes, by default into data/fluid_control:

  summary.dat   one row per pattern: seed, sha256_body, nearest-neighbour statistics, number-variance exponent, S(k -> 0), and the
                passages narrower than the grain and the V traps per obstacle against the grain diameter
  gr.dat        mean g(r) of each class (torus)
  sk.dat        mean radial S(k) of each class
"""
import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
from hgpaths import DATA  # noqa: E402


def read_stats(path):
    header, blocks, cur = {}, {}, None
    for line in open(path):
        if line.startswith('# block:'):
            cur = line.split(':', 1)[1].strip()
            blocks[cur] = []
        elif line.startswith('# ') and ':' in line and cur is None:
            k, v = line[2:].split(':', 1)
            header[k.strip()] = v.strip()
        elif line.startswith('#') or not line.strip():
            continue
        elif cur:
            blocks[cur].append([float(x) for x in line.split()])
    return header, {k: np.array(v) for k, v in blocks.items()}


def make_tables(dirs, out):
    out.mkdir(parents=True, exist_ok=True)
    rows, gr, sk, grains = [], {}, {}, None
    for cls, d in zip(('stealthy', 'fluid'), dirs):
        files = sorted(Path(d).glob('*.stats'))
        if not files:
            sys.exit(f'{d}: no .stats files')
        gs, ss = [], []
        for f in files:
            h, b = read_stats(f)
            g = b['grains']
            grains = g[:, 0] if grains is None else grains
            if not np.allclose(g[:, 0], grains):
                sys.exit(f'{f}: other --grain list')
            s = b['structure_factor']
            s0 = np.average(s[s[:, 0] < 0.3, 1], weights=s[s[:, 0] < 0.3, 2])
            rows.append([cls, h['seed'], h['obstacle_sha256_body'][:16], h['nn_mean_over_a'], h['nn_sd_over_a'],
                         h['alpha_numvar'], f'{s0:.4g}'] + [f'{v:.6g}' for v in g[:, 2]] + [f'{v:.6g}' for v in g[:, 4]])
            gs.append(b['pair_correlation'][:, :2])
            ss.append(s[:, :2])
        gr[cls] = np.mean(gs, axis=0)
        sk[cls] = np.mean(ss, axis=0)
    names = ['class', 'seed', 'sha256_body', 'nn_mean_over_a', 'nn_sd_over_a', 'alpha_numvar', 'S0'] + \
            [f'passages_{v:g}' for v in grains] + [f'v_traps_{v:g}' for v in grains]
    with open(out / 'summary.dat', 'w') as f:
        f.write('# matched-fluid control: one row per pattern (array_stats); passages and V traps per obstacle\n')
        f.write('# S0: mean S(k) over k < 0.3, weighted by modes\n# columns: ' + ' '.join(names) + '\n')
        for r in rows:
            f.write(' '.join(str(x) for x in r) + '\n')
    np.savetxt(out / 'gr.dat', np.c_[gr['stealthy'][:, 0], gr['stealthy'][:, 1], gr['fluid'][:, 1]],
               header='mean g(r) per class (torus)\ncolumns: r g_stealthy g_fluid', fmt='%.6g')
    n = min(len(sk['stealthy']), len(sk['fluid']))
    np.savetxt(out / 'sk.dat', np.c_[sk['stealthy'][:n, 0], sk['stealthy'][:n, 1], sk['fluid'][:n, 1]],
               header='mean radial S(k) per class\ncolumns: k S_stealthy S_fluid', fmt='%.6g')
    print(f'wrote {out}/summary.dat ({len(rows)} patterns), gr.dat, sk.dat')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('stealthy', type=Path, help='directory with the .stats files of the stealthy patterns')
    ap.add_argument('fluid', type=Path, help='directory with the .stats files of the matched fluids')
    ap.add_argument('--output-dir', type=Path, default=DATA / 'fluid_control')
    a = ap.parse_args()
    make_tables((a.stealthy, a.fluid), a.output_dir)


if __name__ == '__main__':
    main()
