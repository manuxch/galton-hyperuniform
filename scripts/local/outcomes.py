#!/usr/bin/env python3
"""Per-arrangement outcomes of the dense runs at d' = 1.2 (B1, B1C, T3, T4): pile share and T_inf per feed rate.

    outcomes.py [--output data/local/outcomes.txt]

Read with the loader of scripts/b1/flow.py from HG_RUNS/b1_results/b1_dense/runs, HG_RUNS/b1c_results/b1c/runs, HG_RUNS/t3_results/t3/runs and
HG_RUNS/t4_results/t4/runs (runs/ by default). One row per (set, class, arrangement, feed rate). B1 has feed rates 0.003-0.1, the others 0.01, 0.03, 0.1.
"""
import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
from hgpaths import DATA, RUNS  # noqa: E402
sys.path.insert(0, str(ROOT / 'scripts' / 'b1'))
import flow  # noqa: E402

SETS = {'B1': 'b1_results/b1_dense/runs', 'B1C': 'b1c_results/b1c/runs', 'T3': 't3_results/t3/runs',
        'T4': 't4_results/t4/runs'}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--output', default=str(DATA / 'local/outcomes.txt'))
    a = ap.parse_args()
    lines = ["# Outcomes of the dense runs at d' = 1.2 per arrangement and feed rate (scripts/local/outcomes.py)",
             '# columns: set class idx Phi T T_inf pile']
    for st, d in SETS.items():
        for r in flow.load([str(RUNS / d)], True):
            if r['d'] != 1.2 or r['cls'] == 'tri':
                continue
            lines.append(f'{st} {r["cls"]} {r["idx"]} {r["rate"]:g} {r["T"]:.5f} {r["T_inf"]:.5f} {r.get("pile", float("nan")):.5f}')
    Path(a.output).write_text('\n'.join(lines) + '\n')
    print(f'{len(lines) - 2} runs -> {a.output}')


if __name__ == '__main__':
    main()
