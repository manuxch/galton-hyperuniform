#!/usr/bin/env python3
"""Loader and controls of the EX output (descriptive).

    from ex_load import load_ex
    D = load_ex()          # dict, see below

Reads the 300 runs of runs/ex (read-only) through `scripts/hg_trajectories.read_trajectories` (the reader
the analysis scripts use: it verifies body size, body_sha256 and n_grains).

Per run: class ('stealthy'|'fluid'), feed rate, arrangement index (arr000-009 of runs/arrays/b1/d1, from the
obstacle_file name), sha256_body, seed index k (0-4), and per grain
    dx_inj   unwrapped lateral position at exit relative to the source centre injection_x (Lx/2):
             dx_inj = (x_inject - injection_x) + dx, with `dx` the simulator's unwrapped displacement
             from the grain's own x_inject (it counts the periodic jumps, src/simulation.cpp: dx = x - jumps*Lx - x_inject);
    dx       the displacement from the grain's own injection point (also kept);
    t_exit   time from the grain's injection to its exit (age at exit; NaN if trapped);
    trapped  the simulator's flag. In dense mode "trapped" means: still in the board when the run ended
             (`rest`: all grains fed and every grain at rest for rest_window); the simulator has no separate
             "pile" class, so trapped grains include grains in traps and grains resting in a pile.
For trapped grains, dx_inj is the position at the end of the run (not an exit position). The rows of a trajectory file are
in order of completion, not of id.

Controls (all raise on failure): 300 runs, 10 arrangements x 2 classes x 3 rates x 5 seeds; n_grains = 2000; ids 0..1999;
exited + trapped = 2000 = header totals = the simulator log; t_exit NaN exactly where trapped; (x_inject + dx - x_exit)
= 0 mod Lx within 1e-3; x_inject inside [injection_x - 2, injection_x + 2]; params_sha256 in header = `done` stamp
= params.sha256; sha256_body in header = manifest = the .obs in runs/arrays/b1/d1; git/box2d the same in all runs.
"""
import hashlib
import re
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
import hgpaths  # noqa: E402
from hg_trajectories import read_trajectories  # noqa: E402

RUNS = hgpaths.RUNS / 'ex'
ARRAYS = hgpaths.RUNS / 'arrays/b1/d1'
LX = 319.573918
INJ_X = 159.786959
LY = 74.912246   # height of the array (Ly in the .obs headers); obstacles span y in [0, Ly]
RATES = [0.000312891, 0.000938673, 0.003128911]
CLASSES = ['stealthy', 'fluid']
N_GRAINS = 2000
N_ARR = 10
N_SEED = 5


def sha256_file(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def body_sha_of_obs(p):
    for line in open(p):
        if line.startswith('# sha256_body:'):
            return line.split(':', 1)[1].strip()
    raise ValueError(f'{p}: no sha256_body')


def obs_hashes():
    """sha256_body of the 20 .obs used: {(class, arr index): sha}."""
    out = {}
    for cls, sub in (('stealthy', 'stealthy'), ('fluid', 'fluid')):
        for p in sorted((ARRAYS / sub).glob('*arr00[0-9]_d1.obs')):
            idx = int(re.search(r'_arr(\d+)_d1', p.name).group(1))
            out[(cls, idx)] = body_sha_of_obs(p)
    return out


def load_ex(runs_dir=RUNS, verbose=False):
    runs_dir = Path(runs_dir)
    obs = obs_hashes()
    assert len(obs) == 20, len(obs)
    manifest = {}
    for line in open(runs_dir / 'manifest.dat'):
        if line.startswith('#') or not line.strip():
            continue
        name, cond, ofile, sha, seed = line.split()
        manifest[name] = (cond, ofile, sha, int(seed))
    assert len(manifest) == 300, len(manifest)
    runs = []
    heads = set()
    for name in sorted(manifest):
        cond, ofile, sha, seed = manifest[name]
        d = runs_dir / 'runs' / name
        hd, c = read_trajectories(d / 'trajectories.dat')
        cls = 'fluid' if name.startswith('fluid') else 'stealthy' if name.startswith('stealthy') else None
        assert cls, name
        idx = int(re.search(r'_arr(\d+)_d1', ofile).group(1))
        k = int(re.search(r'_seed(\d)$', name).group(1))
        rate = float(re.search(r'feed_rate([0-9.]+)', name).group(1))
        assert rate in RATES, rate
        assert obs[(cls, idx)] == sha == hd['obstacle_sha256_body'], f'{name}: sha256_body mismatch'
        assert int(hd['seed']) == seed, name
        assert int(hd['n_grains']) == N_GRAINS and len(c['id']) == N_GRAINS, name
        assert np.array_equal(np.sort(c['id']), np.arange(N_GRAINS)), f'{name}: ids'
        tr = c['trapped']
        assert int(hd['trapped']) == int(tr.sum()) and int(hd['exited']) == int((~tr).sum()), f'{name}: totals vs header'
        assert int(tr.sum()) + int((~tr).sum()) == N_GRAINS
        assert np.array_equal(np.isnan(c['t_exit']), tr), f'{name}: t_exit NaN pattern'
        assert hd['mode'] == 'dense' and hd['stop'] == 'rest' and int(hd['fed']) == N_GRAINS and int(hd['forced_wraps']) == 0, name
        assert np.isclose(float(hd['feed_rate']), rate), name
        # the simulator's own log
        log = (d / 'log.out').read_text()
        m = re.search(r'# done: .*exited (\d+), trapped (\d+)', log)
        assert m and int(m.group(1)) == int(hd['exited']) and int(m.group(2)) == int(hd['trapped']), f'{name}: log totals'
        stamp = (d / 'done').read_text().split()[0]
        assert stamp == (d / 'params.sha256').read_text().split()[0] == hd['params_sha256'], f'{name}: params hash'
        # unwrapped displacement against the recorded (reduced) exit position
        r = (c['x_inject'] + c['dx'] - c['x_exit'] + LX / 2) % LX - LX / 2
        assert np.abs(r).max() < 1e-3, f'{name}: dx inconsistent with x_exit mod Lx ({np.abs(r).max():.2e})'
        assert np.abs(c['x_inject'] - INJ_X).max() <= 2.0 + 1e-4, f'{name}: x_inject outside the source'
        heads.add((hd['git'], hd['box2d'], hd['program']))
        runs.append(dict(name=name, cls=cls, rate=rate, arr=idx, k=k, seed=seed, sha=sha, file_sha=sha256_file(d / 'trajectories.dat'),
                         t_end=float(hd['t_end']), trapped=tr,
                         dx_inj=(c['x_inject'] - INJ_X) + c['dx'], dx=c['dx'], t_exit=c['t_exit'],
                         x_exit=c['x_exit'], x_inject=c['x_inject'], hits=c['hits'], v_min=c['v_min'], id=c['id']))
    assert len(heads) == 1, heads
    cnt = {}
    for r in runs:
        cnt[(r['cls'], r['rate'], r['arr'])] = cnt.get((r['cls'], r['rate'], r['arr']), 0) + 1
    assert len(cnt) == 2 * 3 * N_ARR and set(cnt.values()) == {N_SEED}, 'design not 10 x 2 x 3 x 5'
    git, box2d, prog = next(iter(heads))
    prov = dict(git_sim=git, box2d=box2d, program=prog, manifest_sha=sha256_file(runs_dir / 'manifest.dat')[:16],
                sweep_sha=sha256_file(runs_dir / 'sweep.toml')[:16],
                bodies_sha=hashlib.sha256(''.join(r['file_sha'] for r in runs).encode()).hexdigest()[:16])
    return dict(runs=runs, prov=prov, obs=obs)


def add_state(D):
    """Adds to each run, aligned with the rows of the trajectory file (by grain id): y_end (final y of every grain, from
    state.dat, written by the simulator) and t_inj (injection time). Checks the ids, the trapped flag and x against the
    trajectory file. A grain with trapped = 1 and y_end > Ly rests above the top of the array (the 'pile' at the source);
    the simulator itself has only the exited / trapped flag, this split is derived here."""
    for r in D['runs']:
        s = np.loadtxt(RUNS / 'runs' / r['name'] / 'state.dat')
        pos = {int(i): k for k, i in enumerate(s[:, 0])}
        o = np.array([pos[int(i)] for i in r['id']])
        s = s[o]
        assert np.array_equal(s[:, 3].astype(bool), r['trapped']), r['name']
        assert np.abs((s[:, 4] - r['x_exit'] + LX / 2) % LX - LX / 2).max() < 1e-3, r['name']
        assert np.all(s[~r['trapped'], 5] < 1.0), r['name']      # exited grains are at the bottom
        r['y_end'] = s[:, 5]
        r['t_inj'] = s[:, 2]
        r['pile'] = r['trapped'] & (s[:, 5] > LY)
    return D


def provenance(files=()):
    """Header lines of the output files: git hash of the repo (and tree state), sha256 of the inputs and of the scripts."""
    import subprocess

    def run(*c):
        try:
            return subprocess.run(c, cwd=ROOT, capture_output=True, text=True, check=True).stdout.strip()
        except Exception:
            return 'unknown'
    dirty = run('git', 'status', '--porcelain', '--untracked-files=no')
    lines = [f'# provenance: repository git {run("git", "rev-parse", "--short", "HEAD")}'
             f'{" (tracked files modified)" if dirty not in ("", "unknown") else ""}']
    for f in files:
        f = Path(f)
        lines.append(f'# provenance: sha256 {hashlib.sha256(f.read_bytes()).hexdigest()[:16]} {f.name}')
    return lines


def input_provenance(D):
    p = D['prov']
    return [f'# input: runs/ex, 300 runs; simulator {p["program"]} git {p["git_sim"]} box2d {p["box2d"]}',
            f'# input: sha256 (first 16) manifest.dat {p["manifest_sha"]}, sweep.toml {p["sweep_sha"]}, '
            f'sha of the 300 sha256 of trajectories.dat (in name order) {p["bodies_sha"]}']


if __name__ == '__main__':
    D = load_ex()
    print('controls passed;', len(D['runs']), 'runs;', D['prov'])
