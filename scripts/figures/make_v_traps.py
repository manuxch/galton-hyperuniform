#!/usr/bin/env python3
"""V traps of the five arrangements of data/figure1, for Figs. 1 and S4: writes data/figure1/v_traps.dat.

    make_v_traps.py        # needs bin/array_stats (HG_BIN)

The traps come from the geometry code of the simulator (src/array_structure.cpp, through array_stats --trap-sites), for a grain of diameter 1.
"""
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import hgpaths  # noqa: E402

FAMILIES = ('lattice', 'perturbed-matchv', 'stealthy-chi0.3', 'fluid', 'rsa')
exe = hgpaths.require(hgpaths.BIN / 'array_stats', 'array_stats')
data = hgpaths.DATA / 'figure1'
out = ['# scripts/figures/make_v_traps.py: V traps for a grain of diameter 1, arrangement arr000 of each family, rho_O = 0.2',
       '# columns: family obstacle_i obstacle_j x y (centre of the resting grain, y upwards); a row with one number: V traps per obstacle']
for family in FAMILIES:
    text = subprocess.run([str(exe), '--grain', '1', '--trap-sites', '--voids', '10', '--radii', '2', '--windows', '10', '--kmax', '1', '--gr-rmax', '1',
                           str(data / f'{family}_rho0.2_arr000.obs')], capture_output=True, text=True, check=True).stdout
    block = None
    for line in text.splitlines():
        f = line.split()
        if line.startswith('# block:'):
            block = f[2]
        elif not f or line.startswith('#'):
            continue
        elif block == 'grains':
            out.append(f'{family} {f[4]}')
        elif block == 'trap_sites':
            out.append(f'{family} {f[1]} {f[2]} {float(f[3]):.6f} {float(f[4]):.6f}')
(data / 'v_traps.dat').write_text('\n'.join(out) + '\n')
print(f'{len(out) - 2} rows')
