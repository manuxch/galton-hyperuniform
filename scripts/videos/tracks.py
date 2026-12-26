#!/usr/bin/env python3
"""Reduce the text frames of one run to a compact table of grain positions, for scripts/videos/source_flow.py.

    tracks.py RUN_DIR OUT.npz [--workers N]

Reads RUN_DIR/frames/frm_*.xy (written by the simulator, grains are the lines with id >= 100000) and
RUN_DIR/trajectories.dat + state.dat (through scripts/hg_trajectories) and stores
  frame_t        time of each frame (from the frame header)
  off            CSR offsets of the grain samples of each frame (len nframes + 1)
  gid, gx, gy    grain id, x relative to the source centre (injection_x = Lx/2, wrapped to [-Lx/2, Lx/2)), y
  prev           index (in the flat arrays) of the same grain in the previous frame, -1 if none
  obs_x, obs_y, obs_r   obstacles (x relative to the source), band_bottom, band_top, Lx, top
  exit_t, exit_dx  absolute exit time (t_inject + t_exit) and displacement dx of every grain that exited
Strict: the obstacle block of each frame must be the same size as that of frame 0 and be followed by grain lines;
a grain id appears once per frame after dropping the periodic ghost copies; the frame times must be uniform.
"""
import argparse
import re
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hg_trajectories import read_trajectories  # noqa: E402

INJ_X = 159.786959  # injection_x of the source runs (Lx/2)
N_LINES = 5


def parse_frame(path, nskip=None):
    """Returns (t, nobs_block, gid, gx, gy). nskip: number of lines before the first grain line, None to detect."""
    lines = Path(path).read_text().split('\n')
    t = float(re.match(r'# t = ([\d.]+)', lines[0]).group(1))
    if nskip is None:
        n = 1 + N_LINES
        while n < len(lines) and lines[n] and int(lines[n].split(None, 1)[0]) < 100000:
            n += 1
        nskip = n
    g = [l.split() for l in lines[nskip:] if l]
    if g and int(g[0][0]) < 100000:
        raise ValueError(f'{path}: obstacle block size differs from frame 0')
    if lines[nskip - 1].split(None, 1)[0] != str(nskip - 1 - N_LINES):
        raise ValueError(f'{path}: last obstacle id is not {nskip - 1 - N_LINES}')
    if not g:
        return t, nskip, np.zeros(0, int), np.zeros(0), np.zeros(0)
    a = np.array([[float(v) for v in r[:4]] for r in g])
    gid = a[:, 0].astype(int)
    gid, i = np.unique(gid, return_index=True)  # drops ghost copies (the reduced one is written first)
    return t, nskip, gid - 100000, a[i, 2], a[i, 3]


def _job(args):
    return parse_frame(*args)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('run')
    ap.add_argument('out')
    ap.add_argument('--workers', type=int, default=6)
    a = ap.parse_args()
    run = Path(a.run)
    files = sorted((run / 'frames').glob('frm_*.xy'))
    # frame 0: obstacles and lines
    lines0 = files[0].read_text().split('\n')
    t0, nskip, *_ = parse_frame(files[0])
    ln = {}
    for l in lines0[1:1 + N_LINES]:
        f = l.split()
        ln[int(f[0])] = [float(v) for v in f[2:6]]
    Lx, bb, bt, top = ln[-1][2], ln[-2][1], ln[-3][1], ln[-4][3]
    obs = np.array([[float(v) for v in l.split()[2:5]] for l in lines0[1 + N_LINES:nskip]])
    assert len(obs) == nskip - 1 - N_LINES
    with Pool(a.workers) as p:
        res = p.map(_job, [(f, nskip) for f in files], chunksize=32)
    ft = np.array([r[0] for r in res])
    dts = np.diff(ft)
    # the last frame may be an extra frame at the end of the run (non-multiple step): only the others must be uniform
    uni = np.allclose(dts[:-1], dts[0], atol=1e-6)
    assert uni, f'non-uniform frame times: {dts.min()} {dts.max()}'
    counts = np.array([len(r[2]) for r in res])
    off = np.concatenate([[0], np.cumsum(counts)])
    gid = np.concatenate([r[2] for r in res])
    gx = np.concatenate([r[3] for r in res]) - INJ_X
    gx = (gx + Lx / 2) % Lx - Lx / 2
    gy = np.concatenate([r[4] for r in res])
    prev = -np.ones(len(gid), int)
    lastpos = {}
    for k, r in enumerate(res):
        for j, i in enumerate(r[2]):
            idx = off[k] + j
            if i in lastpos and lastpos[i][0] == k - 1:
                prev[idx] = lastpos[i][1]
            lastpos[i] = (k, idx)
    # exits
    h, c = read_trajectories(run / 'trajectories.dat')
    st = np.loadtxt(run / 'state.dat', comments='#')
    tin = dict(zip(st[:, 0].astype(int), st[:, 2]))
    ex = ~c['trapped']
    ids = c['id'][ex]
    exit_t = np.array([tin[i] for i in ids]) + c['t_exit'][ex]
    o = np.argsort(exit_t)
    np.savez_compressed(a.out, frame_t=ft, off=off, gid=gid, gx=gx, gy=gy, prev=prev,
                        obs_x=((obs[:, 0] - INJ_X + Lx / 2) % Lx) - Lx / 2, obs_y=obs[:, 1], obs_r=obs[:, 2],
                        band_bottom=bb, band_top=bt, Lx=Lx, top=top,
                        exit_t=exit_t[o], exit_dx=c['dx'][ex][o], exit_id=ids[o], n_trapped=int(c['trapped'].sum()))
    print(f'{a.out}: {len(files)} frames (t {ft[0]}..{ft[-1]}), {len(gid)} grain samples, {len(obs)} obstacles, '
          f'{ex.sum()} exits (last at t = {exit_t.max():.2f}), band {bb:.3f}..{bt:.3f}, Lx {Lx}')


if __name__ == '__main__':
    main()
