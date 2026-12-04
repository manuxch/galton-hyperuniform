#!/usr/bin/env python3
"""Secondary V traps of the T4 arrangements (exploratory): per primary trap, stealthy, fluid and the three long-range cutoffs.

    secondary.py [--array-stats bin/array_stats] [--output data/t4/secondary.txt]

The same count as scripts/t3/secondary_traps.py (function `secondary`: a grain of d' = 1.2 trapped in a V trap is a new obstacle, and
the secondary traps it makes with a neighbouring obstacle are counted per primary trap, with the share of primary traps that have
at least one), for the 16 arrangements arr012-arr028 (without arr017) of stealthy-chi0.3 and fluid of the T1 families
(runs/arrays/t1/rho0.2) and for the 16 of each long-range cutoff of T4 (runs/arrays/t4/lr20, lr5, lr2.5). Columns:
class, number of arrangements, mean and standard deviation (n - 1) over them of the secondary traps per trap, and of the share.
"""
import argparse
import glob
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
sys.path.insert(0, str(ROOT / 'scripts' / 't3'))
from hgpaths import BIN, DATA, RUNS  # noqa: E402
import secondary_traps as st  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--array-stats', default=str(BIN / 'array_stats'))
    ap.add_argument('--output', default=str(DATA / 't4/secondary.txt'))
    a = ap.parse_args()
    files = {'stealthy': [st.T1 / 'stealthy-chi0.3' / f'stealthy-chi0.3_rho0.2_arr{i:03d}.obs' for i in st.INDICES],
             'fluid': [st.T1 / 'fluid' / f'fluid_rho0.2_arr{i:03d}.obs' for i in st.INDICES]}
    for cut in ('20', '5', '2.5'):
        files[f'lr{cut}'] = [Path(f) for f in sorted(glob.glob(str(RUNS / f'arrays/t4/lr{cut}/*.obs')))]
    lines = [f"# T4: secondary V traps per primary trap (scripts/t4/secondary.py), grain d' = {st.D:g}",
             '# columns: class n per_trap sd share_with_one sd']
    for cls, fs in files.items():
        v = np.array([st.secondary(f, a.array_stats) for f in fs])
        lines.append(f'{cls} {len(v)} {v[:, 0].mean():.3f} {v[:, 0].std(ddof=1):.3f} {v[:, 1].mean():.3f} {v[:, 1].std(ddof=1):.3f}')
    text = '\n'.join(lines) + '\n'
    Path(a.output).parent.mkdir(parents=True, exist_ok=True)
    Path(a.output).write_text(text)
    print(text, end='')


if __name__ == '__main__':
    main()
