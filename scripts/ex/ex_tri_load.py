#!/usr/bin/env python3
"""Loader and controls of the EX_TRI output: the triangular lattice added to EX (descriptive).

    from ex_tri_load import load_tri
    T = load_tri()

Reads the 60 runs of runs/ex_tri (1 arrangement x 3 feed rates x 20 seeds; sweep scripts/sweeps/ex_tri.toml) with the same reader
and the same per-grain definitions as ex_load.py (dx_inj, t_exit, trapped). Controls (all raise on failure): 60 runs, 3 rates x 20
seeds k = 0..19; n_grains = 2000; ids 0..1999; exited + trapped = 2000 = header totals = the simulator log; t_exit NaN exactly
where trapped; x_inject + dx = x_exit mod Lx within 1e-3; x_inject inside the source; params_sha256 in the header = `done` stamp =
params.sha256; sha256_body in the header = manifest = the .obs of runs/arrays/t1/rho0.2/lattice (recomputed from its body);
git / box2d / program strings equal to those of the EX runs (runs/ex); the obstacle file has Lx, Ly, N, rho_O, R equal to those of
all 20 arrangements of EX; seeds as the launcher assigns them (2001 + 1000 (sha mod 2^20) + k).
"""
import hashlib
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import hgpaths  # noqa: E402
import ex_load as L  # noqa: E402
from ex_load import LX, INJ_X, RATES, N_GRAINS  # noqa: E402
from hg_trajectories import read_trajectories  # noqa: E402

RUNS = hgpaths.RUNS / 'ex_tri'
OBS = hgpaths.RUNS / 'arrays/t1/rho0.2/lattice/lattice_rho0.2_arr000.obs'
N_SEED = 20
SEED_BASE = 2001


def obs_header(p):
    h = {}
    for line in open(p):
        if not line.startswith('#'):
            break
        if ':' in line:
            k, v = line[1:].split(':', 1)
            h[k.strip()] = v.strip()
    return h


def body_sha_recomputed(p):
    body = ''.join(l for l in open(p) if not l.startswith('#'))
    return hashlib.sha256(body.encode()).hexdigest()


def check_obstacles():
    """The lattice file against its own declared checksum and against ALL 20 arrangements of EX (runs/arrays/b1/d1: stealthy and
    fluid, arr000-arr009): Lx, Ly, n_obstacles, R equal to 1e-6 relative, rho_O = 0.2."""
    h = obs_header(OBS)
    sha = body_sha_recomputed(OBS)
    assert sha == h['sha256_body'], 'lattice: sha256_body of the body differs from the header'
    files = sorted((L.ARRAYS / 'stealthy').glob('*arr00[0-9]_d1.obs')) + sorted((L.ARRAYS / 'fluid').glob('*arr00[0-9]_d1.obs'))
    assert len(files) == 20, len(files)
    for f in files:
        ref = obs_header(f)
        for k in ('Lx', 'Ly', 'n_obstacles', 'R'):
            assert abs(float(h[k]) - float(ref[k])) <= 1e-6 * float(ref[k]), f'{f.name}: {k}: {h[k]} vs {ref[k]}'
    assert abs(float(h['rho_O']) - 0.2) < 1e-8
    return h, sha


def load_tri(runs_dir=RUNS, verbose=False):
    runs_dir = Path(runs_dir)
    h, sha_obs = check_obstacles()
    manifest = {}
    for line in open(runs_dir / 'manifest.dat'):
        if line.startswith('#') or not line.strip():
            continue
        name, cond, ofile, sha, seed = line.split()
        manifest[name] = (cond, ofile, sha, int(seed))
    assert len(manifest) == 3 * N_SEED, len(manifest)
    # head of the EX runs (same binary, same git)
    ex_dir = L.RUNS / 'runs'
    hd_ex, _ = read_trajectories(next(ex_dir.iterdir()) / 'trajectories.dat')
    runs, heads = [], set()
    for name in sorted(manifest):
        cond, ofile, sha, seed = manifest[name]
        assert Path(ofile).name == OBS.name and sha == sha_obs, name
        assert seed == SEED_BASE + 1000 * (int(sha, 16) % (1 << 20)) + int(re.search(r'_seed(\d+)$', name).group(1)), f'{name}: seed'
        d = runs_dir / 'runs' / name
        hd, c = read_trajectories(d / 'trajectories.dat')
        assert name.startswith('lattice'), name
        k = int(re.search(r'_seed(\d+)$', name).group(1))
        rate = float(re.search(r'feed_rate([0-9.]+)', name).group(1))
        assert rate in RATES and 0 <= k < N_SEED, name
        assert hd['obstacle_sha256_body'] == sha, f'{name}: sha256_body in the header'
        assert int(hd['seed']) == seed, name
        assert int(hd['n_grains']) == N_GRAINS and len(c['id']) == N_GRAINS, name
        assert np.array_equal(np.sort(c['id']), np.arange(N_GRAINS)), f'{name}: ids'
        tr = c['trapped']
        assert int(hd['trapped']) == int(tr.sum()) and int(hd['exited']) == int((~tr).sum()), f'{name}: totals vs header'
        assert np.array_equal(np.isnan(c['t_exit']), tr), f'{name}: t_exit NaN pattern'
        assert hd['mode'] == 'dense' and hd['stop'] in ('rest', 'empty') and int(hd['fed']) == N_GRAINS and int(hd['forced_wraps']) == 0, name
        assert np.isclose(float(hd['feed_rate']), rate), name
        log = (d / 'log.out').read_text()
        m = re.search(r'# done: .*exited (\d+), trapped (\d+)', log)
        assert m and int(m.group(1)) == int(hd['exited']) and int(m.group(2)) == int(hd['trapped']), f'{name}: log totals'
        stamp = (d / 'done').read_text().split()[0]
        assert stamp == (d / 'params.sha256').read_text().split()[0] == hd['params_sha256'], f'{name}: params hash'
        r = (c['x_inject'] + c['dx'] - c['x_exit'] + LX / 2) % LX - LX / 2
        assert np.abs(r).max() < 1e-3, f'{name}: dx inconsistent with x_exit mod Lx'
        assert np.abs(c['x_inject'] - INJ_X).max() <= 2.0 + 1e-4, f'{name}: x_inject outside the source'
        assert (hd['git'], hd['box2d'], hd['program']) == (hd_ex['git'], hd_ex['box2d'], hd_ex['program']), f'{name}: binary differs from EX'
        heads.add((hd['git'], hd['box2d'], hd['program']))
        runs.append(dict(name=name, rate=rate, k=k, seed=seed, sha=sha, file_sha=L.sha256_file(d / 'trajectories.dat'),
                         t_end=float(hd['t_end']), trapped=tr, dx_inj=(c['x_inject'] - INJ_X) + c['dx'], dx=c['dx'],
                         t_exit=c['t_exit'], x_exit=c['x_exit'], x_inject=c['x_inject'], id=c['id']))
    cnt = {}
    for r in runs:
        cnt[r['rate']] = cnt.get(r['rate'], 0) + 1
    assert set(cnt) == set(RATES) and set(cnt.values()) == {N_SEED}, 'design not 3 rates x 20 seeds'
    for rate in RATES:
        assert sorted(r['k'] for r in runs if r['rate'] == rate) == list(range(N_SEED))
    git, box2d, prog = next(iter(heads))
    prov = dict(git_sim=git, box2d=box2d, program=prog, manifest_sha=L.sha256_file(runs_dir / 'manifest.dat')[:16],
                sweep_sha=L.sha256_file(runs_dir / 'sweep.toml')[:16], obs_sha=sha_obs,
                bodies_sha=hashlib.sha256(''.join(r['file_sha'] for r in runs).encode()).hexdigest()[:16])
    return dict(runs=runs, prov=prov, obs_header=h)


def input_provenance(T):
    p = T['prov']
    return [f'# input: runs/ex_tri, 60 runs; simulator {p["program"]} git {p["git_sim"]} box2d {p["box2d"]}; obstacle sha256_body {p["obs_sha"]}',
            f'# input: sha256 (first 16) manifest.dat {p["manifest_sha"]}, sweep.toml {p["sweep_sha"]}, '
            f'sha of the 60 sha256 of trajectories.dat (in name order) {p["bodies_sha"]}']


if __name__ == '__main__':
    T = load_tri()
    print('controls passed;', len(T['runs']), 'runs;', T['prov'])
