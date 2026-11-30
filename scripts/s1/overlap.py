#!/usr/bin/env python3
"""Overlap of the exit distributions of two grain sizes (stage S1, confirmation half).

    overlap.py --runs DIR [DIR ...] --arrays ARRAYS_DIR [--half confirm] [--output FILE]

For ten (class, pair of sizes) cases, the standard deviation and mean of the lateral displacement dx
(physical units) of the grains of the chosen half that leave, and the overlap coefficient
OVL = sum_bins min(f_a, f_b) of the two normalised histograms. The histograms have 120 equal bins
over the common range of the two samples; among the binnings tried (bin widths of 0.1 to 10 units
over a fixed range, 10 to 400 bins over the common range) this one reproduces the ten published values
to their two decimals, and 117 or 99 to 104 bins already differ in the second decimal for some case.
OVL = 1 - separation of the two distributions; the cases are descriptive, not tests.

RUNS_DIR and ARRAYS_DIR as for scripts/s1/sieve.py (the runs of scripts/sweeps/s1.toml, with trajectories,
and the rescaled arrangements). Default output: data/s1/overlap_confirm.txt.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
sys.path.insert(0, str(ROOT / 'scripts' / 's1'))
from hgpaths import DATA, RUNS  # noqa: E402
import sieve  # noqa: E402

BINS = 120
CASES = [('eps0.25', 1.2, 1.7), ('eps0.3', 1.2, 1.7), ('eps0.4', 1.6, 1.8), ('eps0.4', 1.2, 1.8), ('eps0.25', 0.4, 1.7),
         ('tri', 0.4, 1.8), ('tri', 1.0, 1.7), ('stealthy', 0.4, 1.2), ('fluid', 0.4, 1.2), ('perturbed', 0.4, 1.2)]
HEADER = ('# overlap coefficient OVL of the dx distributions of two sizes (confirm half; 1 - OVL is the separation; descriptive)\n'
          'kind sizes sd_a sd_b mean_a mean_b OVL\n')


def pool(rs, kind, size, half):
    sel = [r['dx'] for r in rs if r['kind'] == kind and abs(r['size'] - size) < 1e-9 and r['half'] == half]
    if not sel:
        raise SystemExit(f'no runs for {kind} d={size:g} in half {half}')
    return np.concatenate(sel)


def overlap(x, y, bins=BINS):
    e = np.linspace(min(x.min(), y.min()), max(x.max(), y.max()), bins + 1)
    fa = np.histogram(x, e)[0] / len(x)
    fb = np.histogram(y, e)[0] / len(y)
    return float(np.minimum(fa, fb).sum())


def table(rs, half):
    out = HEADER
    for kind, a, b in CASES:
        x, y = pool(rs, kind, a, half), pool(rs, kind, b, half)
        out += (f'{kind} {a:g}-{b:g} {x.std(ddof=1):.1f} {y.std(ddof=1):.1f} {x.mean():+.1f} {y.mean():+.1f} '
                f'{overlap(x, y):.2f}\n')
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--runs', nargs='+', required=True)
    ap.add_argument('--arrays', default=str(RUNS / 'arrays' / 's1'))
    ap.add_argument('--half', choices=['dev', 'confirm'], default='confirm')
    ap.add_argument('--output', type=Path, default=DATA / 's1' / 'overlap_confirm.txt')
    a = ap.parse_args()
    rs = sieve.load(argparse.Namespace(runs=a.runs, arrays=a.arrays))
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text(table(rs, 1 if a.half == 'confirm' else 0))
    print(f'wrote {a.output}')


if __name__ == '__main__':
    main()
