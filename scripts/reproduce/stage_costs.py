#!/usr/bin/env python3
"""Cost of reproducing each stage (level C of REPRODUCING.md), from data/compute/ledger.tsv.

    stage_costs.py [--ledger data/compute/ledger.tsv] [--markdown]

One row per stage of the chain (scripts/reproduce/run_stage.sh list): runs, trajectories, core-hours of simulation and of arrangement
generation. The ledger rows are grouped by their segment; the segments that cover more than one stage are split by the item text.
Core-hours are single-thread CPU time (the sum of the wall times of single-threaded runs); the wall time on N cores is about
core-hours / N plus the queue. Stages with no row (topology, x1, local, hp2, hp3, dense_flow, ks, calibration; the six runs of videos are not in the ledger) run no simulation: they
analyse the runs of the other stages.
"""
import argparse
import collections
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
# (segment, substring of the item) -> stage; the first match wins
RULES = [
    ('G1', '', 'g1_bruno2003'),
    ('M2', 'fluid_control', 'fluid_control'),
    ('M2', 'Lx-series', 'lx_series'),
    ('M2', '', 'pilot'),
    ('T1', '', 't1'), ('T2', '', 't2'), ('S1', '', 's1'),
    ('B1C', '', 'b1c'), ('B1', '', 'b1'),
    ('T3', '', 't3'), ('T4', '', 't4'), ('T5', '', 't5'), ('T6', '', 't6'), ('T7', '', 't7'), ('T8', '', 't8'),
    ('R1b', '', 'r1'), ('R1', '', 'r1'),
    ('AC', '', 'ac'), ('EX', '', 'ex'), ('EX_TRI', '', 'ex'), ('HPT_EX', '', 'crossing_field'), ('KP', '', 'keppler'),
]
ORDER = ['fluid_control', 'pilot', 'lx_series', 't1', 't2', 'ac', 's1', 'b1', 'b1c', 't3', 't4', 't5', 't6', 't7', 't8', 'r1', 'ex', 'crossing_field',
         'g1_bruno2003', 'keppler']


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--ledger', type=Path, default=ROOT / 'data/compute/ledger.tsv')
    ap.add_argument('--markdown', action='store_true', help='print a Markdown table')
    a = ap.parse_args()
    agg = collections.defaultdict(lambda: [0, 0, 0.0, 0.0])
    for line in a.ledger.read_text().splitlines():
        if not line.strip() or line.startswith('#'):
            continue
        f = line.split('\t')
        segment, item, kind, runs, traj, hours = f[1], f[2], f[3], int(f[5]), int(f[6]), float(f[7])
        stage = next(s for seg, sub, s in RULES if seg == segment and sub in item)
        row = agg[stage]
        row[0] += runs
        row[1] += traj
        row[2 if kind == 'simulation' else 3] += hours
    head = ('stage', 'runs', 'trajectories', 'simulation core-h', 'generation core-h', 'total core-h')
    rows = [(s, str(v[0]), str(v[1]), f'{v[2]:.2f}', f'{v[3]:.2f}', f'{v[2] + v[3]:.2f}') for s in ORDER for v in [agg[s]]]
    tot = [sum(agg[s][i] for s in ORDER) for i in range(4)]
    rows.append(('total', str(tot[0]), str(tot[1]), f'{tot[2]:.2f}', f'{tot[3]:.2f}', f'{tot[2] + tot[3]:.2f}'))
    if a.markdown:
        print('| ' + ' | '.join(head) + ' |')
        print('|' + '|'.join(['---'] + ['---:'] * 5) + '|')
        for r in rows:
            print('| ' + ' | '.join(r) + ' |')
    else:
        w = [max(len(r[i]) for r in rows + [head]) for i in range(6)]
        for r in [head] + rows:
            print('  '.join(c.rjust(w[i]) if i else c.ljust(w[i]) for i, c in enumerate(r)))


if __name__ == '__main__':
    main()
