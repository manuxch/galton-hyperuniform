#!/usr/bin/env python3
"""Table that checks the rescaling of stage S1 against the grain species of the simulator.

    species_check.py --runs DIR [--output FILE]

DIR holds the run directories of species_check.sh: <case>_species/ (a grain of diameter d' in the original
arrangement, key species_diameter) and <case>_rescaled/ (the unit grain in the arrangement divided by d'),
1000 grains each, same seed. For every case: the fraction T that leaves, the mean and standard deviation (n in the denominator) of dx and
the mean exit time, in physical units (rescaled values multiplied by d' and by sqrt(d')); z = difference of the
two means over its standard error; and the ratios of the standard deviations and of the exit times (species
over rescaled). Default output: data/s1/species_vs_rescaled.txt.
"""
import argparse
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
from hg_trajectories import read_trajectories  # noqa: E402
from hgpaths import DATA  # noqa: E402

# (case, d')
CASES = [('dld0.25', 1.2), ('dld0.25', 1.7), ('stealthy', 0.6), ('tri', 1.4)]
DIR = {'dld0.25': 'dld025', 'stealthy': 'stealthy', 'tri': 'tri'}
HEADER = ("# Verification of the rescaling of S1 against the species of the simulator (12/11/2026, branch b0-species).\n"
          "# A grain of diameter d' in the original arrangement (species_diameter: d') against the unit grain in the arrangement\n"
          "# divided by d' (rescale_arrays.py). 1000 grains each, seed 7, max_time 2000. dx and t_exit in physical units\n"
          "# (rescaled values multiplied by d' and sqrt(d')). z = difference of means over its standard error.\n"
          "case      d'   species: T  mean dx  sd dx  t_exit | rescaled: T  mean dx  sd dx  t_exit | z     sd ratio  t ratio\n")


def stats(run, scale_x, scale_t):
    head, cols = read_trajectories(Path(run) / 'trajectories.dat')
    ok = ~cols['trapped']
    dx = cols['dx'][ok] * scale_x
    n = len(dx)
    mean = dx.mean()
    sd = math.sqrt(((dx - mean) ** 2).sum() / n)
    texit = cols['t_exit'][ok].mean() * scale_t
    return ok.sum() / len(ok), mean, sd, texit, n


def table(runs):
    out = HEADER
    for case, d in CASES:
        base = Path(runs) / f'{DIR[case]}_d{d:g}'
        sp = stats(f'{base}_species', 1.0, 1.0)
        rs = stats(f'{base}_rescaled', d, math.sqrt(d))
        z = (sp[1] - rs[1]) / math.sqrt(sp[2] ** 2 / sp[4] + rs[2] ** 2 / rs[4])
        out += (f'{case:<9} {d:<4g} {sp[0]:.3f} {sp[1]:+6.2f} {sp[2]:6.2f} {sp[3]:6.1f} | {rs[0]:.3f} {rs[1]:+7.2f} {rs[2]:6.2f} '
                f'{rs[3]:6.1f} | {z:+.1f}  {sp[2] / rs[2]:.3f}  {sp[3] / rs[3]:.3f}\n')
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--runs', required=True)
    ap.add_argument('--output', type=Path, default=DATA / 's1' / 'species_vs_rescaled.txt')
    a = ap.parse_args()
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text(table(a.runs))
    print(f'wrote {a.output}')


if __name__ == '__main__':
    main()
