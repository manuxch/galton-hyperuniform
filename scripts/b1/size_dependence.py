#!/usr/bin/env python3
"""Grain-size dependence of the stealthy-minus-fluid difference in the dense monodisperse flow (stage B1).

    size_dependence.py --dense DIR [DIR ...] [--output FILE]

For every grain size d' and feed rate Phi of the survey, the means over the arrangements of the stealthy and of the
matched-fluid class of two outcomes (piles: the share of trapped grains that touch another trapped grain; T_inf: the
stationary transmission), their difference stealthy - fluid and its 95 % Welch interval over the arrangements
(flow.py; the difference of the means is summed with math.fsum). Values are rounded to four
decimals. DIR: run directories of scripts/sweeps/b1_dense.toml (default: runs/b1_results/b1_dense/runs). Both halves of the arrangements are used. The third column is the number of
arrangements per class. Default output: data/b1/size_dependence.tsv. The published file has CRLF line ends and the
column name n_arreglos for n_arrays; the script writes the CRLF and the English name.
"""
import argparse
import csv
import io
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
sys.path.insert(0, str(ROOT / 'scripts' / 'b1'))
from hgpaths import DATA, RUNS  # noqa: E402
import flow  # noqa: E402

SIZES = [1.0, 1.2, 1.4, 1.5]
RATES = [0.003, 0.01, 0.03, 0.1]
HEADER = ['d_prime', 'Phi', 'n_arrays', 'pile_stealthy', 'pile_fluid', 'delta_pile', 'lo_pile', 'hi_pile', 'delta_Tinf', 'lo_Tinf', 'hi_Tinf']


def r4(x):
    return round(float(x), 4)


def welch(a, b):
    """flow.welch_interval with the difference of the means summed exactly (math.fsum), so that a difference that falls
    on a rounding tie (0.00175) does not depend on the order in which the runs are listed."""
    m, lo, hi = flow.welch_interval(a, b)
    exact = math.fsum(a) / len(a) - math.fsum(b) / len(b)
    return exact, lo + (exact - m), hi + (exact - m)


def table(dense):
    buf = io.StringIO()
    w = csv.writer(buf, delimiter='\t')   # the published table has the csv module's CRLF line ends
    w.writerow(HEADER)
    for d in SIZES:
        for rate in RATES:
            sel = {c: [r for r in dense if r['cls'] == c and r['d'] == d and r['rate'] == rate and 'pile' in r]
                   for c in ('stealthy', 'fluid')}
            s, f = sel['stealthy'], sel['fluid']
            if not s or not f:
                continue
            if len(s) != len(f):
                raise SystemExit(f'd={d:g} Phi={rate:g}: {len(s)} stealthy and {len(f)} fluid runs')
            pile = welch([r['pile'] for r in s], [r['pile'] for r in f])
            tinf = welch([r['T_inf'] for r in s], [r['T_inf'] for r in f])
            w.writerow([d, rate, len(s), r4(np.mean([r['pile'] for r in s])), r4(np.mean([r['pile'] for r in f])),
                        *[r4(v) for v in pile], *[r4(v) for v in tinf]])
    return buf.getvalue()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--dense', nargs='+', type=Path, default=[RUNS / 'b1_results' / 'b1_dense' / 'runs'])
    ap.add_argument('--output', type=Path, default=DATA / 'b1' / 'size_dependence.tsv')
    a = ap.parse_args()
    dense = flow.load(a.dense, True)
    a.output.parent.mkdir(parents=True, exist_ok=True)
    with open(a.output, 'w', newline='') as fh:
        fh.write(table(dense))
    print(f'wrote {a.output}')


if __name__ == '__main__':
    main()
