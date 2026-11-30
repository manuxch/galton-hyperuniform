#!/usr/bin/env python3
"""Trapped fraction per arrangement against its structural predictors (Lx-series pilot).

    traps_vs_structure.py COLLECT_DIR ARRAYS_DIR [--classes stealthy,fluid] [--rho 0.2]
                          [--observable trapped_fraction] [--table FILE] [--output FILE]

COLLECT_DIR holds <class>_rho<rho>_Lx<Lx>.arr (launch.py collect); ARRAYS_DIR holds
Lx<q>/rho<rho>/stats/<class>_*.stats (array_stats of every arrangement, as make_arrays.py writes
them), matched to the .arr rows by obstacle_sha256_body. Per width, a least-squares fit

    value = c0 + c_class [class == second] + sum_k b_k z_k

with z_k the standardized predictors of each set (none; V traps at d = 1; plus passages and the
accessible fraction; plus the nearest-neighbour spread and the V traps at d = 0.6 and 2). c_class is
the class difference left once the predictors are accounted for. Its standard error is the OLS one
(the measurement error of each value is in the residual). The pooled c_class over the widths is
the inverse-variance mean. --table writes the joined per-arrangement table.
"""
import argparse
import re
import sys
from pathlib import Path

import numpy as np

PREDICTORS = ['passages_1', 'v_traps_1', 'accessible_1', 'nn_sd', 'v_traps_0.6', 'v_traps_2']
SETS = [[], ['v_traps_1'], ['passages_1', 'v_traps_1', 'accessible_1'], PREDICTORS]


def read_stats(path):
    """(header, {grain: row of the grains block}) of an array_stats file."""
    header, grains, block = {}, {}, None
    for line in open(path):
        if line.startswith('# block:'):
            block = line.split(':', 1)[1].strip()
        elif line.startswith('#'):
            m = re.match(r'# (\w+): (.*)', line)
            if m and block is None:
                header[m.group(1)] = m.group(2).strip()
        elif block == 'grains' and line.strip():
            f = [float(x) for x in line.split()]
            grains[f[0]] = f[1:]
    return header, grains


def predictors(header, grains):
    # grains columns: passages passages_per_obstacle v_traps v_traps_per_obstacle v_traps_per_area accessible
    def g(d, k):
        for key in grains:
            if abs(key - d) < 1e-9:
                return grains[key][k]
        sys.exit(f'no grain {d} in the array_stats block')
    return {'passages_1': g(1, 1), 'v_traps_1': g(1, 3), 'accessible_1': g(1, 5), 'nn_sd': float(header['nn_sd_over_a']),
            'v_traps_0.6': g(0.6, 3), 'v_traps_2': g(2, 3)}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('collect')
    ap.add_argument('arrays')
    ap.add_argument('--classes', default='stealthy,fluid')
    ap.add_argument('--rho', default='0.2')
    ap.add_argument('--observable', default='trapped_fraction')
    ap.add_argument('--a', type=float, default=None, help='length unit of the widths (default rho^(-1/2))')
    ap.add_argument('--table', help='write the joined per-arrangement table here')
    ap.add_argument('--output', help='write the fits here instead of standard output')
    args = ap.parse_args()
    classes = args.classes.split(',')
    a = args.a or float(args.rho) ** -0.5

    widths = sorted({float(re.search(r'_Lx([0-9.]+)\.arr$', p.name).group(1))
                     for p in Path(args.collect).glob(f'{classes[0]}_rho{args.rho}_Lx*.arr')})
    if not widths:
        sys.exit(f'{args.collect}: no tables')
    out = [f'# traps_vs_structure.py: {args.observable}, {args.collect}, {args.arrays}, rho {args.rho}',
           f'# class effect = mean({classes[1]}) - mean({classes[0]}) at equal predictors',
           '# columns: Lx/a predictors M c_class se rel_to_mean_A R2']
    rows = ['# columns: Lx/a class sha256_body value se ' + ' '.join(PREDICTORS)]
    pooled = {i: [] for i in range(len(SETS))}
    for Lx in widths:
        q = round(Lx / a)
        y, cl, X = [], [], []
        for k, c in enumerate(classes):
            values = {}
            for line in open(Path(args.collect) / f'{c}_rho{args.rho}_Lx{Lx:g}.arr'):
                if line.startswith('#'):
                    continue
                f = line.split()
                if f[2] == args.observable:
                    values[f[0]] = (float(f[4]), float(f[5]))
            stats = sorted((Path(args.arrays) / f'Lx{q}' / f'rho{args.rho}' / 'stats').glob(f'{c}_*.stats'))
            seen = set()
            for p in stats:
                h, g = read_stats(p)
                sha = h['obstacle_sha256_body']
                if sha not in values:
                    continue
                seen.add(sha)
                pr = predictors(h, g)
                v, se = values[sha]
                y.append(v)
                cl.append(k)
                X.append([pr[n] for n in PREDICTORS])
                rows.append(f'{q} {c} {sha} {v:.6g} {se:.4g} ' + ' '.join(f'{pr[n]:.6g}' for n in PREDICTORS))
            if seen != set(values):
                sys.exit(f'{c} Lx {Lx:g}: {len(set(values) - seen)} arrangements without array_stats')
        y, cl, X = np.array(y), np.array(cl, float), np.array(X)
        meanA = y[cl == 0].mean()
        for i, sel in enumerate(SETS):
            cols = [np.ones(len(y)), cl] + [(X[:, PREDICTORS.index(n)] - X[:, PREDICTORS.index(n)].mean())
                                            / X[:, PREDICTORS.index(n)].std() for n in sel]
            A = np.column_stack(cols)
            b = np.linalg.lstsq(A, y, rcond=None)[0]
            r = y - A @ b
            s2 = r @ r / (len(y) - A.shape[1])
            se = float(np.sqrt(s2 * np.linalg.inv(A.T @ A)[1, 1]))
            r2 = 1 - r @ r / ((y - y.mean()) @ (y - y.mean()))
            pooled[i].append((b[1], se))
            out.append(f'{q} {"+".join(sel) or "none"} {len(y)} {b[1]:.5g} {se:.3g} {b[1] / meanA:+.4f} {r2:.3f}')
    out.append('# pooled over widths (inverse variance): predictors c_class se')
    for i, sel in enumerate(SETS):
        c = np.array(pooled[i])
        w = 1 / c[:, 1] ** 2
        out.append(f'pooled {"+".join(sel) or "none"} {np.sum(w * c[:, 0]) / w.sum():.5g} {w.sum() ** -0.5:.3g}')
    text = '\n'.join(out) + '\n'
    if args.output:
        Path(args.output).write_text(text)
    else:
        sys.stdout.write(text)
    if args.table:
        Path(args.table).write_text('\n'.join(rows) + '\n')


if __name__ == '__main__':
    main()
