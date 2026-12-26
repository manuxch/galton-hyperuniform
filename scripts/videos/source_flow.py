#!/usr/bin/env python3
"""Four dense runs fed from a central source: Online Resource 2 and its last frame, Fig. 6.

    source_flow.py video OUT.mp4 [--runs DIR] [--workers N] [--tmax T] [--dt DT] [--tmpdir DIR]    # needs ffmpeg
    source_flow.py final OUT.npz [--runs DIR]          # reduce the final state of the four runs to one small file (data/videos/final_state.npz)
    source_flow.py still FINAL.npz OUT.png             # Fig. 6 from that file (scripts/figures/figures.py 6)

Panels: triangular lattice, stealthy, matched fluid and RSA, at the same scale; the vertical coordinate is the depth below the top of the obstacle band.
Every trajectory segment between two simulation frames is accumulated, for the whole video, in a density image per panel (path length per pixel), drawn in
the colour of the class with an opacity that grows with the logarithm of the density, on a scale common to the four panels. Below, histograms of the exit
displacement of the grains that have left. The video advances DT (1 by default) per frame at 30 frames per second; the chunks are rendered in parallel and
joined without re-encoding.

Input of `video` and `final`: DIR/source_<class>/tracks.npz (scripts/videos/tracks.py), DIR = runs/videos by default. The text uses the font Iwona Condensed
Light when it is installed (TeX Live package iwona) and DejaVu Sans otherwise.
"""
import argparse
import glob
import logging
import re
import subprocess
import sys
from multiprocessing import Pool
from pathlib import Path

import matplotlib  # noqa: E402
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.collections import EllipseCollection  # noqa: E402
from matplotlib.colors import to_rgba  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import hgpaths  # noqa: E402

RUNS = hgpaths.RUNS / 'videos'
FINAL = None        # a file written by `final`, in place of the tracks
FPS = 30
W, H, DPI = 1920, 1080, 100
WIN = 36.0        # half-width of the window in d
YMAX = 98.0       # height of the window in d (sim y from 0 to 98)
PH = 580.0        # panel height in px (aspect 72:98 kept); width PH * 2 WIN / YMAX
GAP = 30.0        # gap between panels in px
A_MAX = 0.80      # alpha of the densest pixels of the trail image
D0 = 0.6          # log scale: alpha ~ log(1 + D / D0); D = path length (px) per pixel after the 3x3 blur
DREF_Q = 99.0     # percentile of the final density inside the band (all panels together) mapped to A_MAX
STEP_PX = 0.5     # spacing of the points that rasterise a segment, in px
HOLD = 3.0        # seconds of the final state held at the end
BIN = 2.0
DXLIM = 60.0
NP = 4
CLASSES = [  # key, run dir, title, colour
    ('tr', 'source_triangular', 'triangular lattice', '#009E73'),
    ('st', 'source_stealthy', 'stealthy (hyperuniform)', '#0072B2'),
    ('fl', 'source_fluid', 'matched fluid', '#D55E00'),
    ('rs', 'source_rsa', 'random (RSA)', '#B5448F'),
]

_D = None


def load():
    global _D
    if _D is None:
        if FINAL is not None:
            z = np.load(FINAL)
            _D = {k: {f.split('/')[1]: z[f] for f in z.files if f.startswith(k + '/')} for k, *_ in CLASSES}
            for D in _D.values():
                D['density'] = D['density'].astype(float)
            return _D
        _D = {k: dict(np.load(RUNS / d / 'tracks.npz')) for k, d, _, _ in CLASSES}
        for D in _D.values():
            # The simulator writes one extra frame at the end of the run (non-multiple step), after removing the trapped
            # grains ("grains inside 0"): it is not a state of the system, so it is dropped (the last uniform frame has them).
            ft = D['frame_t']
            if len(ft) > 2 and ft[-1] - ft[-2] < ft[1] - ft[0] - 1e-6:
                D['frame_t'] = ft[:-1]
                D['off'] = D['off'][:-1]
    return _D


def band_top():
    """Top of the obstacle band in sim y (the origin of the depth); the same in the four runs (checked)."""
    v = {float(d['band_top']) for d in load().values()}
    assert len(v) == 1, v
    return v.pop()


def setup_fonts():
    for path in font_manager.findSystemFonts() + glob.glob('/usr/share/texmf*/fonts/opentype/**/*wona*', recursive=True) \
            + glob.glob('/usr/share/texlive/texmf-dist/fonts/opentype/**/*wona*', recursive=True):
        if re.fullmatch(r'iwonacondl(ight)?[-_]regular\.otf', Path(path).name.lower()):
            font_manager.fontManager.addfont(path)
            logging.getLogger('matplotlib.font_manager').setLevel(logging.ERROR)     # the font has the weight 300 only
            plt.rcParams['font.family'] = font_manager.FontProperties(fname=path).get_name()
            break
    plt.rcParams['font.size'] = 17
    plt.rcParams['mathtext.fontset'] = 'dejavusans'
    plt.rcParams['mathtext.default'] = 'regular'


class Scene:
    def __init__(self):
        setup_fonts()
        self.D = load()
        self.bt = band_top()
        self.dmin = self.bt - YMAX       # depth at the top edge of the window (sim y = YMAX): negative, above the band
        self.fig = plt.figure(figsize=(W / DPI, H / DPI), dpi=DPI)
        fig = self.fig
        ph = PH
        pw = ph * 2 * WIN / YMAX
        top_px = 70.0
        self.nx, self.ny = int(round(pw)), int(round(ph))
        self.axp, self.dyn = {}, {}
        total = NP * pw + (NP - 1) * GAP
        x0 = (W - total) / 2
        centers = np.array([x0 + pw / 2 + i * (pw + GAP) for i in range(NP)])
        edges = np.arange(-DXLIM, DXLIM + BIN / 2, BIN)
        self.edges = edges
        for (k, _, title, col), cx in zip(CLASSES, centers):
            D = self.D[k]
            ax = fig.add_axes([(cx - pw / 2) / W, 1 - (top_px + ph) / H, pw / W, ph / H])
            ax.set_xlim(-WIN, WIN)
            ax.set_ylim(self.bt, self.dmin)   # depth below the top of the band, inverted: 0 at the band top, down is positive
            ax.set_aspect('equal', adjustable='box')
            ax.set_xticks([-30, -15, 0, 15, 30])
            ax.set_yticks([0, 20, 40, 60, 80])   # depth, d
            if k != CLASSES[0][0]:
                ax.set_yticklabels([])
            ax.tick_params(length=3, labelsize=14, pad=2)
            ax.set_xlabel('x - x$_{inj}$  (d)', fontsize=15, labelpad=1)
            if k == CLASSES[0][0]:
                ax.set_ylabel('depth  (d)', fontsize=15, labelpad=1)
            ax.set_title(title, fontsize=24, color=col, pad=8)
            for s in ax.spines.values():
                s.set_linewidth(0.8)
            m = np.abs(D['obs_x']) < WIN + 1
            ax.add_collection(EllipseCollection(2 * D['obs_r'][m], 2 * D['obs_r'][m], 0, units='xy',
                                                offsets=np.c_[D['obs_x'][m], self.bt - D['obs_y'][m]], offset_transform=ax.transData,
                                                facecolors='#555555', edgecolors='none', zorder=2))
            ax.axhline(self.bt, color='k', lw=1.0, zorder=3)   # exit line (sim y = 0)
            for yb in (self.bt - D['band_bottom'], self.bt - D['band_top']):   # depths of the band edges
                ax.axhline(yb, color='#888888', lw=0.7, ls=(0, (4, 4)), zorder=1)
            ax.axvline(0, color='#999999', lw=0.6, ls=(0, (1, 3)), zorder=1)
            tr = ax.imshow(np.zeros((self.ny, self.nx, 4)), extent=(-WIN, WIN, self.bt, self.dmin), origin='upper',
                           interpolation='nearest', aspect='equal', zorder=4)
            ax.set_xlim(-WIN, WIN)
            ax.set_ylim(self.bt, self.dmin)
            gr = EllipseCollection([], [], 0, units='xy', offsets=np.zeros((0, 2)), offset_transform=ax.transData,
                                   facecolors=to_rgba(col, 1.0), edgecolors='#222222', linewidths=0.7, zorder=5)
            ax.add_collection(gr)
            self.axp[k] = ax
            self.dyn[k] = {'trail': tr, 'grains': gr, 'col': col}
        # histogram
        hx0, hx1 = x0, x0 + total
        ah = fig.add_axes([hx0 / W, 100.0 / H, (hx1 - hx0) / W, 245.0 / H])
        self.ah = ah
        ah.set_xlim(-DXLIM, DXLIM)
        cmax = 0
        for k, *_ in CLASSES:
            h, _ = np.histogram(self.D[k]['exit_dx'], bins=edges)
            cmax = max(cmax, h.max())
        ah.set_ylim(0, 1.12 * cmax)
        ah.tick_params(length=3, labelsize=15)
        ah.set_xlabel('exit displacement  $\\Delta x$ = x$_{exit}$ - x$_{inject}$  (d)', fontsize=18, labelpad=2)
        ah.set_ylabel('grains per 2 d bin', fontsize=15)
        ah.yaxis.set_label_coords(-0.0205, 0.5)   # the axes start close to the left edge of the figure
        ah.axvline(0, color='#999999', lw=0.6, ls=(0, (1, 3)))
        ah.spines[['top', 'right']].set_visible(False)
        for i, (k, _, title, col) in enumerate(CLASSES):
            fill = ah.stairs(np.zeros(len(edges) - 1), edges, fill=True, color=to_rgba(col, 0.16), lw=0, zorder=2)
            line = ah.stairs(np.zeros(len(edges) - 1), edges, color=col, lw=2.0, zorder=3)
            txt = ah.text(0.995, 0.98 - 0.14 * i, '', transform=ah.transAxes, ha='right', va='top', color=col, fontsize=17)
            self.dyn[k].update(fill=fill, line=line, txt=txt)
        self.ttxt = fig.text(30 / W, 18 / H, '', fontsize=22, ha='left', va='center')
        fig.text(1 - 30 / W, 18 / H, 'One realisation per class (a single trajectory, chaotic dynamics): illustrative, not a statistical comparison.',
                 fontsize=15, ha='right', va='center', color='#333333')
        self.acc = {k: np.zeros(self.nx * self.ny) for k, *_ in CLASSES}
        self.last = {k: -1 for k, *_ in CLASSES}
        fin = []
        for k, *_ in CLASSES:
            self.add(k, -1, len(self.D[k]['frame_t']) - 1)
            b = self.blur(self.acc[k])
            b = b[int(round((3.0 - self.dmin) * self.ny / YMAX)):]   # depth > 3 d: below the feed column, the entry stream is not the scale
            fin.append(b[b > 0])
            self.acc[k][:] = 0
            self.last[k] = -1
        self.dref = float(np.percentile(np.concatenate(fin), DREF_Q))
        self.fig.canvas.draw()
        self.bg = self.fig.canvas.copy_from_bbox(self.fig.bbox)
        self.dyn_artists = []
        for k, *_ in CLASSES:
            d = self.dyn[k]
            self.dyn_artists += [d['trail'], d['grains'], d['fill'], d['line'], d['txt']]
        self.dyn_artists.append(self.ttxt)
        self.hmax = {k: len(self.D[k]['exit_t']) for k, *_ in CLASSES}

    def add(self, k, fa, fb):
        """Accumulates in acc[k] the path length (px) of the segments ending in the frames fa+1..fb."""
        D = self.D[k]
        if 'density' in D:      # the reduced final state holds the image accumulated over the whole run
            self.acc[k] += D['density']
            return
        lo, hi = D['off'][fa + 1], D['off'][fb + 1]
        idx = np.arange(lo, hi)
        p = D['prev'][idx]
        ok = p >= 0
        idx, p = idx[ok], p[ok]
        sx, sy = self.nx / (2 * WIN), self.ny / YMAX
        u0, v0 = (D['gx'][p] + WIN) * sx, (self.bt - D['gy'][p] - self.dmin) * sy   # image row 0 = shallowest depth (top)
        u1, v1 = (D['gx'][idx] + WIN) * sx, (self.bt - D['gy'][idx] - self.dmin) * sy
        L = np.hypot(u1 - u0, v1 - v0)
        n = np.maximum(1, np.ceil(L / STEP_PX)).astype(int)
        r = np.repeat(np.arange(len(n)), n)
        j = np.arange(len(r)) - np.repeat(np.cumsum(n) - n, n)
        q = (j + 0.5) / n[r]
        u = u0[r] + q * (u1[r] - u0[r])
        v = v0[r] + q * (v1[r] - v0[r])
        w = (L / n)[r]
        iu, iv = np.floor(u).astype(int), np.floor(v).astype(int)
        m = (iu >= 0) & (iu < self.nx) & (iv >= 0) & (iv < self.ny)
        self.acc[k] += np.bincount(iv[m] * self.nx + iu[m], weights=w[m], minlength=self.nx * self.ny)

    def blur(self, flat):
        a = flat.reshape(self.ny, self.nx)
        b = a.copy() * 0.5
        b[:, 1:] += 0.25 * a[:, :-1]
        b[:, :-1] += 0.25 * a[:, 1:]
        c = b * 0.5
        c[1:] += 0.25 * b[:-1]
        c[:-1] += 0.25 * b[1:]
        return c

    def frame(self, t):
        for k, *_ in CLASSES:
            D = self.D[k]
            d = self.dyn[k]
            ft = D['frame_t']
            f = int(np.clip(np.searchsorted(ft, t + 1e-6, side='right') - 1, 0, len(ft) - 1))
            lo, hi = D['off'][f], D['off'][f + 1]
            gid, gx, gy = D['gid'][lo:hi], D['gx'][lo:hi], D['gy'][lo:hi]
            if t > ft[-1] + 1e-6:   # past the last frame of this run: only the grains that stay (trapped) are drawn, not one still in flight
                keep = ~np.isin(gid, D['exit_id'])
                gx, gy = gx[keep], gy[keep]
            d['grains'].set(widths=np.ones(len(gx)), heights=np.ones(len(gx)), offsets=np.c_[gx, self.bt - gy])
            if f < self.last[k]:
                self.acc[k][:] = 0
                self.last[k] = -1
            if f > self.last[k]:
                self.add(k, self.last[k], f)
                self.last[k] = f
            db = self.blur(self.acc[k])
            img = np.zeros((self.ny, self.nx, 4))
            img[:, :, :3] = to_rgba(d['col'])[:3]
            img[:, :, 3] = np.minimum(A_MAX, A_MAX * np.log1p(db / D0) / np.log1p(self.dref / D0))
            d['trail'].set_data(img)
            n = int(np.searchsorted(D['exit_t'], t, side='right'))
            h, _ = np.histogram(D['exit_dx'][:n], bins=self.edges)
            d['fill'].set_data(h)
            d['line'].set_data(h)
            d['txt'].set_text(f"{CLASSES[[c[0] for c in CLASSES].index(k)][2]}:  {n} grains exited")
        self.ttxt.set_text(f't = {t:.0f}   (reduced units, d = g = 1)')
        self.fig.canvas.restore_region(self.bg)
        for art in self.dyn_artists:
            self.fig.draw_artist(art)
        return np.asarray(self.fig.canvas.buffer_rgba())[:, :, :3]


_S = None


def worker(args):
    ci, times, outdir = args
    global _S
    if _S is None:
        _S = Scene()
    out = Path(outdir) / f'chunk_{ci:04d}.mp4'
    cmd = ['ffmpeg', '-loglevel', 'error', '-y', '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-s', f'{W}x{H}', '-r', str(FPS),
           '-i', '-', '-c:v', 'libx264', '-pix_fmt', 'yuv420p', '-crf', '20', '-preset', 'medium', '-g', '60',
           '-movflags', '+faststart', str(out)]
    pr = subprocess.Popen(cmd, stdin=subprocess.PIPE)
    for t in times:
        pr.stdin.write(np.ascontiguousarray(_S.frame(t)).tobytes())
    pr.stdin.close()
    assert pr.wait() == 0
    return str(out)


def end_time():
    """The runs end at different times: the video lasts until the last frame of the longest one (a run that ended earlier keeps its last frame)."""
    return max(float(d['frame_t'][-1]) for d in load().values())


def final_state(out):
    """Final state of the four runs, in one file: last frame, exits, obstacles near the window and accumulated density (three significant digits)."""
    s = Scene()
    z = {}
    for k, *_ in CLASSES:
        D = s.D[k]
        lo, hi = D['off'][-2], D['off'][-1]
        s.add(k, -1, len(D['frame_t']) - 1)
        near = np.abs(D['obs_x']) < WIN + 1
        z.update({f'{k}/frame_t': D['frame_t'][-1:], f'{k}/off': np.array([0, hi - lo]), f'{k}/density': s.acc[k].astype(np.float16)})
        z.update({f'{k}/{v}': D[v][lo:hi] for v in ('gid', 'gx', 'gy')})
        z.update({f'{k}/{v}': D[v][near] for v in ('obs_x', 'obs_y', 'obs_r')})
        z.update({f'{k}/{v}': D[v] for v in ('exit_t', 'exit_dx', 'exit_id', 'band_bottom', 'band_top')})
    np.savez_compressed(out, **z)


def still(final, png):
    """Fig. 6: the last frame of the video, from the file written by final_state()."""
    global FINAL, _D
    FINAL, _D = Path(final), None
    with plt.rc_context(matplotlib.rcParamsDefault):
        plt.imsave(png, Scene().frame(float(np.ceil(end_time()))))


def video(out, workers, tmax, dt, chunk, tmpdir):
    tmax = tmax if tmax is not None else float(np.ceil(end_time()))
    times = np.arange(0, tmax + 1e-9, dt)
    times = np.concatenate([times, np.full(int(HOLD * FPS), times[-1])])
    chunks = [times[i:i + chunk] for i in range(0, len(times), chunk)]
    tmp = (tmpdir or out.parent / 'chunks').resolve()
    tmp.mkdir(parents=True, exist_ok=False)
    with Pool(workers) as p:
        files = p.map(worker, [(i, c, tmp) for i, c in enumerate(chunks)], chunksize=1)
    lst = tmp / 'list.txt'
    lst.write_text(''.join(f"file '{f}'\n" for f in files))
    subprocess.run(['ffmpeg', '-loglevel', 'error', '-y', '-f', 'concat', '-safe', '0', '-i', str(lst), '-c', 'copy',
                    '-movflags', '+faststart', str(out)], check=True)
    print(out, len(times), 'frames,', f'{len(times) / FPS:.1f} s')


def main():
    global RUNS
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('action', choices=['video', 'final', 'still'])
    ap.add_argument('files', type=Path, nargs='+')
    ap.add_argument('--runs', type=Path, default=RUNS)
    ap.add_argument('--workers', type=int, default=8)
    ap.add_argument('--tmax', type=float, default=None)
    ap.add_argument('--dt', type=float, default=1.0)
    ap.add_argument('--chunk', type=int, default=120)
    ap.add_argument('--tmpdir', type=Path, default=None)
    a = ap.parse_args()
    if len(a.files) != (2 if a.action == 'still' else 1):
        ap.error('still takes FINAL.npz and OUT.png; video and final take the output file')
    RUNS = a.runs
    if a.action == 'video':
        video(a.files[0], a.workers, a.tmax, a.dt, a.chunk, a.tmpdir)
    elif a.action == 'final':
        final_state(a.files[0])
    else:
        still(*a.files)


if __name__ == '__main__':
    main()
