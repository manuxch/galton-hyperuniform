#!/usr/bin/env python3
"""Last table of the Supplementary Information: runs, grains and core-hours of every study behind the paper.

    make_runs_table.py [--ledger data/compute/ledger.tsv] [--output FILE]

Reads the compute ledger (one row per closed batch of work: date, segment, item, kind, machine, runs, trajectories, core_hours,
source, note; data/compute/ledger.tsv holds them) and groups the rows into the studies of the
table. Runs and trajectories add up over the rows of kind `simulation`; the core-hours of the simulation column are the
simulation rows, those of the generation column the rows of kind `generation` (CPU time of the generators and fits). Each row of
the table and the totals are rounded from the exact sums, so the rows may not add up to the total in the last digit.
Numbers of trajectories are written with two significant digits (three for the contact coefficients and the total). The output is the body of the
LaTeX tabular of the supplement (default: standard output).
"""
import argparse
import csv
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
from hgpaths import DATA  # noqa: E402

# (label as printed, selectors: (segment, item prefix or ''), significant digits of the trajectories)
STUDIES = [
    (r'comparison with Ref.~\cite{bruno2003}', [('G1', '')], 2),
    (r'comparison with Ref.~\cite{keppler2026}', [('KP', '')], 2),
    ('single grains, three types of array', [('M2', 'matched fluid fit'), ('M2', 'pilot arrangements'), ('M2', 'pilot sweep')], 2),
    ('single grains, six other types', [('T1', '')], 2),
    ('channel width', [('M2', 'Lx-series')], 2),
    ('arrival at traps', [('T2', '')], 2),
    ('step correlations', [('AC', '')], 2),
    ('grain size, single grains', [('S1', '')], 2),
    ('dense flow, grain size and feed rate', [('B1', '')], 2),
    ('dense flow, stealthy and fluid', [('B1C', '')], 2),
    ('separated traps', [('T3', '')], 2),
    ('restored fluctuations', [('T4', '')], 2),
    (r'modified $\nb$', [('T5', '')], 2),
    (r'modified $\pt$', [('T6', '')], 2),
    ('remaining difference, first set', [('T7', '')], 2),
    ('remaining difference, second set', [('T8', '')], 2),
    ('contact coefficients', [('R1', '')], 3),
    ('second injection sequence', [('R1b', '')], 2),
    ('exit distributions, stealthy and fluid', [('EX', '')], 2),
    ('exit distributions, triangular lattice', [('EX_TRI', '')], 2),
    ('crossing field of the plume', [('HPT_EX', '')], 2),
]


def read_ledger(path):
    rows = []
    for rec in csv.reader((l for l in open(path) if not l.startswith('#')), delimiter='\t'):
        rows.append(dict(segment=rec[1], item=rec[2], kind=rec[3], runs=int(rec[5]), traj=int(rec[6]), hours=float(rec[7])))
    return rows


def select(rows, selectors):
    out = []
    for r in rows:
        if any(r['segment'] == s and r['item'].startswith(p) for s, p in selectors):
            out.append(r)
    return out


def sums(rs):
    sim = [r for r in rs if r['kind'] == 'simulation']
    return (sum(r['runs'] for r in sim), sum(r['traj'] for r in sim), sum(r['hours'] for r in sim),
            sum(r['hours'] for r in rs if r['kind'] == 'generation'))


def sci(n, digits):
    e = int(math.floor(math.log10(n)))
    m = round(n / 10 ** e, digits - 1)
    if m >= 10:
        m, e = m / 10, e + 1
    return rf'${m:.{digits - 1}f}\times10^{e}$'


def one_decimal(x):
    return '--' if x == 0 else f'{x:.1f}'


def table(rows):
    used, lines = set(), []
    tot = [0, 0, 0.0, 0.0]
    for label, sel, digits in STUDIES:
        rs = select(rows, sel)
        if not rs:
            raise SystemExit(f'no ledger rows for {label}')
        used.update(map(id, rs))
        runs, traj, sim, gen = sums(rs)
        for k, v in enumerate((runs, traj, sim, gen)):
            tot[k] += v
        lines.append(f'{label} & {runs} & {sci(traj, digits)} & {one_decimal(sim)} & {one_decimal(gen)}\\\\')
    unused = [r for r in rows if id(r) not in used]
    if unused:
        raise SystemExit('ledger rows not in any study: ' + '; '.join(f'{r["segment"]} {r["item"][:40]}' for r in unused))
    lines.append(r'\midrule')
    lines.append(f'total & {tot[0]} & {sci(tot[1], 3)} & {one_decimal(tot[2])} & {one_decimal(tot[3])}\\\\')
    return '\n'.join(lines) + '\n'


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--ledger', type=Path, default=DATA / 'compute' / 'ledger.tsv')
    ap.add_argument('--output', type=Path)
    a = ap.parse_args()
    text = table(read_ledger(a.ledger))
    if a.output:
        a.output.write_text(text)
    else:
        sys.stdout.write(text)


if __name__ == '__main__':
    main()
