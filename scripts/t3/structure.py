#!/usr/bin/env python3
"""Structure of the T3 arrangements: V-trap spacing, trap density, g(r) and low-k S(k), per class.

    structure.py --grain 1.2 --class stealthy 'GLOB[,GLOB...]' --class fluid '...' [--class sep '...'] [--output FILE]

Per arrangement, with bin/array_stats (open in y for the traps, as the grains see them; periodic in y for g(r) and S(k), as generated):
traps per unit area for grains of diameter DG, the share of traps whose nearest trap is closer than r DG (r = 1, 1.25, 1.5, 2, 2.5, 3),
g(r) up to 3 mean spacings and the mean S(k) for k a < 1. Per class: means and the between-arrangement sd. Then, for each class, the rms
over r of its mean g(r) minus the mean g(r) of the first class (the reference), and minus that of every other class.
"""
import argparse
import glob
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
from hgpaths import BIN  # noqa: E402
SHARES = (1.0, 1.25, 1.5, 2.0, 2.5, 3.0)


def one(binary, path, dg):
    r = subprocess.run([binary, '--grain', f'{dg:g}', '--trap-sites', '--voids', '1000', '--radii', '2', '--windows', '10',
                        '--gr-rmax', '3', '--periodic-y', 'yes', str(path)], capture_output=True, text=True, check=True)
    blocks, block = {}, None
    for line in r.stdout.splitlines():
        if line.startswith('# block:'):
            block = line.split()[2]
            blocks.setdefault(block, [])
        elif line.strip() and not line.startswith('#') and block:
            blocks[block].append(line.split())
    head = {l.split(':')[0][2:]: l.split(':', 1)[1].strip() for l in open(path) if l.startswith('# ') and ':' in l}
    lx, ly = float(head['Lx']), float(head['Ly'])
    a = (float(head['rho_O'])) ** -0.5
    sites = np.array([[float(v[3]), float(v[4])] for v in blocks['trap_sites']])
    tree = cKDTree(np.column_stack([sites[:, 0] % lx, sites[:, 1]]), boxsize=[lx, 1e9])
    nn = tree.query(tree.data, k=2)[0][:, 1] / dg
    gr = np.array([[float(v[0]), float(v[1])] for v in blocks['pair_correlation']])
    sk = np.array([[float(v[0]), float(v[1])] for v in blocks['structure_factor']])
    # The last structure_factor block is the periodic-in-y one when both are written; take the last k < 1/a rows.
    low = sk[sk[:, 0] * a < 1.0]
    return dict(dens=len(sites) / (lx * ly), shares=np.array([np.mean(nn < s) for s in SHARES]), g=gr[:, 1], r=gr[:, 0] / a,
                s_low=low[:, 1].mean() if len(low) else np.nan)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--grain', type=float, default=1.2)
    ap.add_argument('--class', dest='classes', nargs=2, action='append', metavar=('LABEL', 'GLOB'), required=True)
    ap.add_argument('--array-stats', default=str(BIN / 'array_stats'))
    ap.add_argument('--output')
    a = ap.parse_args()
    res = {}
    for label, pattern in a.classes:
        files = sorted({f for g in pattern.split(',') for f in glob.glob(g)})
        if not files:
            sys.exit(f'{label}: no file matches {pattern}')
        res[label] = [one(a.array_stats, f, a.grain) for f in files]
    lines = [f'# T3 structure, grain {a.grain:g} (reference units); per class: n, traps per area, share of traps with the nearest trap '
             f'closer than r grain diameters (r = {", ".join(f"{s:g}" for s in SHARES)}), mean S(k) for k a < 1; between-arrangement sd in brackets',
             '# columns: class n traps_per_area ' + ' '.join(f'nn_lt_{s:g}' for s in SHARES) + ' S_low']
    for label, rs in res.items():
        d = np.array([r['dens'] for r in rs])
        sh = np.array([r['shares'] for r in rs])
        sl = np.array([r['s_low'] for r in rs])
        lines.append(f'{label} {len(rs)} {d.mean():.5f}[{d.std(ddof=1):.5f}] ' +
                     ' '.join(f'{m:.4f}[{s:.4f}]' for m, s in zip(sh.mean(0), sh.std(0, ddof=1))) + f' {sl.mean():.4f}[{sl.std(ddof=1):.4f}]')
    lines.append('# rms over r < 3 a of the difference of the class-mean g(r): row minus column')
    labels = list(res)
    gm = {k: np.mean([r['g'] for r in v], axis=0) for k, v in res.items()}
    rr = res[labels[0]][0]['r']
    mask = rr > 0.3
    lines.append('# ' + ' '.join(labels))
    for k in labels:
        lines.append(k + ' ' + ' '.join(f'{np.sqrt(np.mean((gm[k][mask] - gm[j][mask]) ** 2)):.4f}' for j in labels))
    text = '\n'.join(lines) + '\n'
    if a.output:
        Path(a.output).write_text(text)
    print(text, end='')


if __name__ == '__main__':
    main()
