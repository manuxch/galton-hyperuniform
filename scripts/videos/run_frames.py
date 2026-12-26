#!/usr/bin/env python3
"""The six runs with position frames behind the two videos and Fig. 6.

    run_frames.py [--out runs/videos] [--jobs N] [--only NAME ...]

  dense_stealthy, dense_fluid                                      Online Resource 1: grains d' = 1.2 fed uniformly across the width, Phi = 0.01 (two runs
                                                                   of the sweep b1_dense repeated with frames)
  source_triangular, source_stealthy, source_fluid, source_rsa     Online Resource 2 and Fig. 6: grains d' = 1 fed from a central source at the highest
                                                                   feed rate (runs of the sweeps ex and ex_tri repeated with frames; the RSA run is new)

Parameters: examples/params.in with the values of RUNS below. Needs the arrangements of stages t1 and b1 (runs/arrays). A finished run is skipped.
Each run takes 1 to 5 min and leaves 1000 to 4300 text frames (0.2 to 0.8 GB): scripts/videos/tracks.py reduces those of the source runs.
"""
import argparse
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import hgpaths  # noqa: E402

COMMON = dict(mode='dense', max_time=1000, rest_window=20, rest_speed=0.001, restitution_grain=0.5, friction_grain=0.3, trajectory_format='columnar',
              state_file='state.dat', output_dir='.')
UNIFORM = dict(COMMON, n_grains=2500, n_live=2500, feed_rate=0.01, frame_interval=1000)
SOURCE = dict(COMMON, n_grains=2000, n_live=2000, feed_rate=0.003128911, quiet_window=200, injection_x=159.786959, injection_spread=2, frame_interval=500)
RUNS = {
    'dense_stealthy': ('b1/d1.2/stealthy/stealthy-chi0.3_rho0.2_arr000_d1.2.obs', 12217001, UNIFORM),
    'dense_fluid': ('b1/d1.2/fluid/fluid_rho0.2_arr008_d1.2.obs', 940074001, UNIFORM),
    'source_triangular': ('t1/rho0.2/lattice/lattice_rho0.2_arr000.obs', 925067001, SOURCE),
    'source_stealthy': ('b1/d1/stealthy/stealthy-chi0.3_rho0.2_arr000_d1.obs', 445333001, SOURCE),
    'source_fluid': ('b1/d1/fluid/fluid_rho0.2_arr000_d1.obs', 382014001, SOURCE),
    'source_rsa': ('t1/rho0.2/rsa/rsa_rho0.2_arr000.obs', 418341001, SOURCE),
}


def run(out, name):
    obstacles, seed, values = RUNS[name]
    obstacles = hgpaths.require(hgpaths.RUNS / 'arrays' / obstacles, 'arrangement (stages t1 and b1)')
    d = out / name
    if (d / 'state.dat').exists():
        return f'{name}: done before'
    d.mkdir(parents=True, exist_ok=True)
    text = (hgpaths.EXAMPLES / 'params.in').read_text().rstrip('\n') + '\n'
    for key, value in dict(values, obstacle_file=obstacles, seed=seed).items():
        text, n = re.subn(rf'^{key}\s*:.*$', f'{key}: {value}', text, flags=re.M)
        if n == 0:                       # an optional key that the example does not set
            text += f'{key}: {value}\n'
    (d / 'params.in').write_text(text)
    with open(d / 'stderr.txt', 'w') as err:
        subprocess.run([str(hgpaths.BIN / 'hyperGalton2D'), 'params.in'], cwd=d, stdout=subprocess.DEVNULL, stderr=err, check=True)
    return f'{name}: done'


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--out', type=Path, default=hgpaths.RUNS / 'videos')
    ap.add_argument('--jobs', type=int, default=6)
    ap.add_argument('--only', nargs='+', choices=RUNS, default=list(RUNS))
    a = ap.parse_args()
    hgpaths.require(hgpaths.BIN / 'hyperGalton2D', 'hyperGalton2D')
    with ThreadPoolExecutor(a.jobs) as pool:
        for line in pool.map(lambda n: run(a.out.resolve(), n), a.only):
            print(line)


if __name__ == '__main__':
    main()
