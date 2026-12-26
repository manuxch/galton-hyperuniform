#!/usr/bin/env python3
"""Dense flow through a stealthy array and its matched fluid (Online Resource 1).

    dense_flow.py [OUT.mp4] [--runs DIR] [--workers N]      # needs ffmpeg; OUT = DIR/online_resource_1.mp4, DIR = runs/videos

Input: DIR/dense_stealthy and DIR/dense_fluid (scripts/videos/run_frames.py): d' = 1.2, rho_O = 0.2, Phi = 0.01, 2500 grains fed uniformly across the
width, one frame per unit of time. A grain is drawn light while it moves, in a mid tone once at rest (displacement below REST in one frame) and dark when at
rest and touching another grain at rest (a pile, contact distance 1.05). Font: STIX Two Text when installed, STIXGeneral otherwise.
"""
import argparse
import os
import re
import subprocess
import sys
import tempfile
from multiprocessing import Pool
from pathlib import Path

import matplotlib
import numpy as np
from matplotlib import font_manager
from matplotlib.collections import EllipseCollection
from scipy.spatial import cKDTree

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import hgpaths  # noqa: E402

FPS = 30
W, H, DPI = 1920, 1312, 100
PW, TOPM, GAPM, BOTM = 1840, 44, 46, 48   # panel width, space above each panel for its title, gap, bottom text (px)
REST = 0.02          # displacement per unit time below which a grain counts as at rest
PILE = 1.05          # contact distance of the pile definition (scripts/b1/flow.py)
TITLE = {'stealthy': 'stealthy hyperuniform ($\\chi=0.3$)', 'fluid': 'matched fluid (not hyperuniform)'}
COL = {'stealthy': ('#9cc3e8', '#2a78d6', '#0b2f63'), 'fluid': ('#f6c09c', '#eb6834', '#6e2405')}   # moving, at rest, in a pile


def parse(path):
    lines = Path(path).read_text().split('\n')
    t = float(re.match(r'# t = ([\d.]+)', lines[0]).group(1))
    ob, gr = [], {}
    for l in lines[1:]:
        if not l:
            continue
        f = l.split()
        i = int(f[0])
        if i < 0:
            continue
        if i >= 100000:
            gr.setdefault(i, (float(f[2]), float(f[3])))   # the first copy is the reduced one; drop ghosts
        else:
            ob.append((float(f[2]), float(f[3]), float(f[4])))
    return t, np.array(ob), gr


def geometry(run):
    log = (run / 'log.out').read_text()
    band = [float(v) for v in re.search(r'obstacle band: y in \[([\d.]+), ([\d.]+)\)', log).groups()]
    top = float(re.search(r'entry zone: y in \[[\d.]+, ([\d.]+)\)', log)[1])
    f0 = sorted((run / 'frames').glob('frm_*.xy'))[0]
    lx = float(re.search(r'-1 2 [\d.]+ [\d.]+ ([\d.]+)', f0.read_text())[1])
    return band, top, lx


def classify(prev, cur):
    ids = np.array(sorted(cur), int)
    xy = np.array([cur[i] for i in ids]) if len(ids) else np.zeros((0, 2))
    state = np.zeros(len(ids), int)
    if prev is not None and len(ids):
        for k, i in enumerate(ids):
            p = prev.get(i)
            if p is not None and abs(p[0] - xy[k, 0]) < 1 and np.hypot(p[0] - xy[k, 0], p[1] - xy[k, 1]) < REST:
                state[k] = 1
        rest = np.where(state == 1)[0]
        if len(rest) > 1:
            d, _ = cKDTree(xy[rest]).query(xy[rest], k=2)
            state[rest[d[:, 1] < PILE]] = 2
    return xy, state


ARGS = None


def _init(args):
    global ARGS
    ARGS = args
    has = any(f.name == 'STIX Two Text' for f in font_manager.fontManager.ttflist)
    plt.rcParams.update({'font.family': 'STIX Two Text' if has else 'STIXGeneral', 'mathtext.fontset': 'stix'})


def render(job):
    k, files = job
    classes, geo, tmp = ARGS
    fig = plt.figure(figsize=(W / DPI, H / DPI), dpi=DPI)
    fig.patch.set_facecolor('white')
    band, top, lx = geo
    ph_px = PW * top / lx
    pw, ph = PW / W, ph_px / H
    out = {}
    for j, c in enumerate(classes):
        kc = min(k, len(files[c]) - 1)          # a run that ended earlier holds its last frame
        _, ob, prev = parse(files[c][kc - 1]) if kc > 0 else (None, None, None)
        t, ob, cur = parse(files[c][kc])
        xy, st = classify(prev, cur)
        y0 = 1 - (TOPM + j * (ph_px + TOPM + GAPM) + ph_px) / H
        ax = fig.add_axes([(W - PW) / 2 / W, y0, pw, ph])
        ax.set_xlim(0, lx)
        ax.set_ylim(0, top)
        ax.axis('off')
        ax.add_patch(plt.Rectangle((0, 0), lx, top, facecolor='none', edgecolor='#999999', lw=0.8, zorder=3, clip_on=False))
        ax.add_patch(plt.Rectangle((0, band[0]), lx, band[1] - band[0], color='#f3f3f3', zorder=0, lw=0))
        ax.add_collection(EllipseCollection(2 * ob[:, 2], 2 * ob[:, 2], 0, units='xy', offsets=ob[:, :2],
                                            offset_transform=ax.transData, facecolors='#555555', zorder=1))
        if len(xy):
            cols = np.array(COL[c])[st]
            ax.add_collection(EllipseCollection(np.ones(len(xy)), np.ones(len(xy)), 0, units='xy', offsets=xy,
                                                offset_transform=ax.transData, facecolors=cols, edgecolors='none',
                                                zorder=2))
        npile, nrest = int((st == 2).sum()), int((st >= 1).sum())
        fig.text((W - PW) / 2 / W, y0 + ph + 8 / H, TITLE[c], fontsize=17, ha='left', va='bottom', color=COL[c][2])
        fig.text(1 - (W - PW) / 2 / W, y0 + ph + 8 / H, f'at rest: {nrest}    in piles: {npile}' +
                 (f'  ({npile / nrest:.0%})' if nrest else ''), fontsize=15, ha='right', va='bottom', color='#333333')
        out[c] = t
    t = max(out.values())
    fig.text((W - PW) / 2 / W + 6 / W, 14 / H, f'$t$ = {t:5.0f} $\\sqrt{{d/g}}$', fontsize=16, ha='left', va='bottom')
    fig.text(1 - (W - PW) / 2 / W, 14 / H, "$d'=1.2$, $\\rho_O=0.2$, $\\Phi=0.01$; grains: light, moving; mid, at rest; dark, at rest in a pile",
             fontsize=14, ha='right', va='bottom', color='#333333')
    p = Path(tmp) / f'f{k:05d}.png'
    fig.savefig(p, dpi=DPI)
    plt.close(fig)
    return str(p)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('out', type=Path, nargs='?')
    ap.add_argument('--runs', type=Path, default=hgpaths.RUNS / 'videos')
    ap.add_argument('--workers', type=int, default=6)
    ap.add_argument('--hold', type=float, default=3.0, help='seconds of the final state at the end')
    a = ap.parse_args()
    out = a.out or a.runs / 'online_resource_1.mp4'
    classes = ('stealthy', 'fluid')
    runs = {c: a.runs / f'dense_{c}' for c in classes}
    files = {}
    for c in classes:
        fs = sorted((runs[c] / 'frames').glob('frm_*.xy'))
        while len(fs) > 1 and 'grains inside 0' in fs[-1].read_text().split('\n', 1)[0]:
            fs.pop()                             # the frame written at the end of the run holds no grains
        files[c] = fs
    nf = max(len(v) for v in files.values())
    geo = [geometry(runs[c]) for c in classes]
    if not np.allclose(geo[0][0] + [geo[0][1], geo[0][2]], geo[1][0] + [geo[1][1], geo[1][2]]):
        sys.exit('the two runs have different geometry')
    with tempfile.TemporaryDirectory(dir=os.environ.get('TMPDIR')) as tmp:
        with Pool(a.workers, initializer=_init, initargs=((classes, geo[0], tmp),)) as pool:
            pool.map(render, [(k, files) for k in range(nf)], chunksize=8)
        for h in range(int(a.hold * FPS)):
            os.link(Path(tmp) / f'f{nf - 1:05d}.png', Path(tmp) / f'f{nf + h:05d}.png')
        subprocess.run(['ffmpeg', '-y', '-loglevel', 'error', '-framerate', str(FPS), '-i', f'{tmp}/f%05d.png',
                        '-c:v', 'libx264', '-preset', 'veryfast', '-crf', '20', '-pix_fmt', 'yuv420p', str(out)], check=True)


if __name__ == '__main__':
    main()
