#!/usr/bin/env python3
"""Class means of the dense survey (Figs. 5 and 7 and the survey tables of the Supplementary Information).

    survey.py --dense DIR --dilute DIR --output data/b1/survey.tsv

DIR: run directories of scripts/sweeps/b1_dense.toml and b1_dilute.toml. One row per class, grain size d' and feed rate Phi: number of arrangements (for the
triangular lattice, seeds), steady transmission T_inf and pile fraction (flow.py), each with the half-width of its 95 % Student-t interval. Phi = 0 is the
dilute reference, where T is the fraction of single grains that cross the band and there are no piles.
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import flow  # noqa: E402


def mean_hw(x):
    m, lo, _ = flow.t_interval(x)
    return f'{m:.4f}\t{m - lo:.4f}'


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--dense', nargs='+', required=True)
    ap.add_argument('--dilute', nargs='+', required=True)
    ap.add_argument('--output', type=Path, required=True)
    a = ap.parse_args()
    dense, dilute = flow.load(a.dense, True), flow.load(a.dilute, False)
    if not dense or not dilute:
        raise SystemExit('no runs found')
    for r in dilute:
        r['rate'] = 0.0
    out = ['# scripts/b1/survey.py: dense survey, class means and half-widths of the 95 % t interval over arrangements (triangular lattice: seeds)',
           '# Phi = 0: single grains, the dilute reference of the same arrangements; T is then the fraction that crosses the band',
           '# columns: class d Phi n T_inf half_width pile_fraction half_width']
    cells = {}
    for r in dense + dilute:
        cells.setdefault((r['cls'], r['d'], r['rate']), []).append(r)
    for (cls, d, rate), rs in sorted(cells.items()):
        pile = mean_hw([r['pile'] for r in rs]) if rate > 0 else 'nan\tnan'
        out.append(f'{cls}\t{d}\t{rate:g}\t{len(rs)}\t{mean_hw([r["T_inf" if rate > 0 else "T"] for r in rs])}\t{pile}')
    a.output.write_text('\n'.join(out) + '\n')
    print(f'{len(cells)} cells -> {a.output}')


if __name__ == '__main__':
    main()
