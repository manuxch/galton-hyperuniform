#!/usr/bin/env python3
"""Calibration runs of separate_traps: a set of parameter choices applied to the same start fluids, and what they do to the traps.

    calibrate_separate_traps.py --input 'FLUID_GLOB' --potential POT --out DIR --arm LABEL 'FLAGS' [--arm LABEL 'FLAGS' ...]
        [--grain 1.2] [--sweeps 1000] [--created DATE] [--jobs N]
        [--reference LABEL 'GLOB' ...] [--structure FILE] [--descriptors FILE]

separate_traps (tools/separate_traps.cpp) takes the points of a fluid arrangement and runs a Monte Carlo that adds energy terms
for close V traps (--penalty), for passages a trapped grain closes (--block), for third obstacles next to a trap holder
(--triplet), for narrow passages (--narrow) and a reward per trap (--reward). The strength of each term was chosen by trying
several values on a few start fluids and looking at the traps. For every ARM (LABEL and the separate_traps flags, as one
string) and every file of FLUID_GLOB it writes DIR/LABEL/LABEL_rho<rho>_arr<NNN>.obs with seed = the arrangement index NNN of the
start file (the rule of the production scripts), then

  --structure FILE    the structure table of scripts/t3/structure.py: one row per arm (and per --reference class): traps per
                      unit area, share of traps with the nearest trap closer than r grain diameters, g(r) and S(k) low
  --descriptors FILE  mean over the arrangements of each arm (and reference) of the descriptors of scripts/local/descriptors.py:
                      traps per area, mean number of passages a trapped grain closes per trap (block), share of traps with
                      the nearest trap closer than 1.5 d (nn15) and narrow pairs per obstacle.

Calibrations of the published stages (start fluids from the survey fluids, potential data/fluid_control/fluid_rho0.2_chi0.3.pot):
  scripts/t3/calibration.sh   penalty and reward of the stage with separated traps (1000 sweeps, 12 arms)
  scripts/t5/calibration.sh   passages a trapped grain closes (3000 sweeps)
  scripts/t6/calibration.sh   third obstacles next to a trap holder (3000 sweeps)
  scripts/t8/calibration.sh   narrow-pair term (3000 sweeps)
The cost is the one of the production arrangement: 3000 sweeps of a 4800-obstacle fluid take about 13.5 minutes of one core, so
a calibration with many arms and start fluids is hours of core time; run it with --jobs as many cores as there are runs.
"""
import argparse
import glob
import re
import shlex
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from hgpaths import BIN  # noqa: E402


def run_one(binary, src, dst, potential, grain, sweeps, seed, created, flags):
    cmd = [binary, '--input', str(src), '--potential', str(potential), '--grain', f'{grain:g}', '--sweeps', str(sweeps),
           '--seed', str(seed), '--output', str(dst)] + shlex.split(flags)
    if created:
        cmd += ['--created', created]
    r = subprocess.run(cmd, capture_output=True, text=True, check=True)
    return f'{dst.name}: ' + '; '.join(line.split(': ', 1)[-1] for line in r.stderr.strip().splitlines()[:3])


def descriptors(classes):
    sys.path.insert(0, str(ROOT / 'scripts' / 'local'))
    import descriptors as dsc
    lines = ['# mean over the arrangements of each class of the local descriptors (scripts/local/descriptors.py), grain 1.2',
             '# columns: class n traps_per_area block nn15 narrow']
    for label, files in classes.items():
        d = [dsc.describe(Path(f)) for f in files]
        lines.append(f'{label} {len(d)} ' + ' '.join(f'{np.mean([x[k] for x in d]):.5f}' for k in ('traps', 'block', 'nn15', 'narrow')))
    return '\n'.join(lines) + '\n'


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--input', required=True, help='glob of the start fluids')
    ap.add_argument('--potential', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--arm', nargs=2, action='append', metavar=('LABEL', 'FLAGS'), required=True)
    ap.add_argument('--grain', type=float, default=1.2)
    ap.add_argument('--sweeps', type=int, default=1000)
    ap.add_argument('--created')
    ap.add_argument('--jobs', type=int, default=12)
    ap.add_argument('--reference', nargs=2, action='append', metavar=('LABEL', 'GLOB'), default=[])
    ap.add_argument('--structure')
    ap.add_argument('--descriptors')
    ap.add_argument('--binary', default=str(BIN / 'separate_traps'))
    a = ap.parse_args()
    starts = sorted(glob.glob(a.input))
    if not starts:
        sys.exit(f'no start fluid matches {a.input}')
    out = Path(a.out)
    jobs, classes = [], {}
    for label, flags in a.arm:
        (out / label).mkdir(parents=True, exist_ok=True)
        classes[label] = []
        for src in starts:
            m = re.search(r'_rho([\d.]+)_arr(\d+)', Path(src).name)
            if not m:
                sys.exit(f'{src}: name without _rho<rho>_arr<NNN>')
            dst = out / label / f'{label}_rho{m[1]}_arr{m[2]}.obs'
            classes[label].append(str(dst))
            jobs.append((a.binary, src, dst, a.potential, a.grain, a.sweeps, int(m[2]), a.created, flags))
    with ThreadPoolExecutor(a.jobs) as ex:
        for line in ex.map(lambda j: run_one(*j), jobs):
            print(line)
    refs = {label: sorted(glob.glob(g)) for label, g in a.reference}
    if a.structure:
        cmd = [sys.executable, str(ROOT / 'scripts' / 't3' / 'structure.py'), '--grain', f'{a.grain:g}', '--output', a.structure]
        for label, files in {**refs, **classes}.items():
            cmd += ['--class', label, ','.join(files)]
        subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
        print(f'wrote {a.structure}')
    if a.descriptors:
        Path(a.descriptors).write_text(descriptors({**refs, **classes}))
        print(f'wrote {a.descriptors}')


if __name__ == '__main__':
    main()
