#!/usr/bin/env python3
"""Figures of the paper and of its Supplementary Information, drawn from the tables under data/ (scripts/hgpaths.py) in the style of style.py.

    python3 scripts/figures/figures.py                  # all of them -> figures/
    python3 scripts/figures/figures.py 2 S4             # some of them
    python3 scripts/figures/figures.py --out DIR        # write to DIR (default: $HG_FIGURES, else <repo>/figures)

  1   fig1_system.pdf            channel, arrays of five types, S(k), g(r) and the plane (w_1, sigma_m)
  2   gm2_dispersion.pdf         dispersivity against sigma_m; trapped fraction and descent velocity against V traps
  3   gm3_widths.pdf             variance between arrays against the channel width
  4   gm4_memory.pdf             correlation between lateral steps; segregation intensity of two streams
  5   gm5_transmission.pdf       steady transmission against feed rate, per grain size
  6   fig_ex_lastframe.png       final state of dense runs fed from a central source (last frame of Online Resource 2)
  7   gm7_piles.pdf              pile fraction against grain size and feed rate
  8   gm8_origin.pdf             pile fraction against the cutoff length, n_b and phi_3
  S1  figS1_contact.pdf          contact model against Bruno et al. (2003)
  S2  figS_keppler.pdf           exit distribution in the board of Keppler et al. (2026)
  S3  figS2_fluid_potential.pdf  pair potential of the matched fluid
  S4  fig_descriptors.pdf        w_1, sigma_m and V traps on one array of five types
  S5  gmS_trapped_sigma.pdf      trapped fraction against sigma_m
  S6  fig3_self_averaging.pdf    L_x times the variance between arrays, six observables
  S7  gmS_exit_width.pdf         exit distributions of two grain sizes
  S8  fig4_t2.pdf                capture against trap depth and arrival conditions
  S9  fig_size_window.pdf        stealthy against matched fluid for every grain size and feed rate

Figure S1 also shows points read from the figures of Bruno et al., Eur. Phys. J. E 11, 131 (2003), which are not distributed with the repository: put
them in $HG_BRUNO_DATA (data/g1_bruno2003/README.md gives the format). Without them it shows only our data. The two videos (Online Resources 1 and 2) are
made by scripts/reproduce/run_stage.sh videos.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import hgpaths  # noqa: E402
import readers as rd  # noqa: E402
import style as S  # noqa: E402

DATA = hgpaths.DATA
OUT = hgpaths.FIGURES
OBST, PATH, TRAP, MODIFIED, NOISE = '#2a78d6', '#222222', '#e8590c', '#b8860b', '#5a4bb5'
FIVE = ('lattice', 'perturbed-matchv', 'stealthy-chi0.3', 'fluid', 'rsa')     # the arrays of data/figure1
CLS = {'stealthy': (S.STEALTHY, 'D', r'stealthy, $\chi=0.3$'), 'fluid': (S.FLUID, 'o', 'matched fluid'),
       'perturbed': (S.PERTURBED, 's', 'perturbed lattice'), 'perturbed-matchs': (S.PERTURBED, '^', r'perturbed ($\sigma_m$)'),
       'rsa': (S.RSA, 'v', 'RSA'), 'lattice': (S.LATTICE, 'P', 'triangular lattice')}

# Figs. S2 and S9: open frame, ticks at the bottom and left only
PLAIN = {'legend.fontsize': 7, 'xtick.top': False, 'ytick.right': False, 'axes.spines.top': False, 'axes.spines.right': False,
         'savefig.bbox': 'tight', 'savefig.dpi': 400, 'figure.constrained_layout.h_pad': 0.04167, 'figure.constrained_layout.w_pad': 0.04167}


def save(fig, name):
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / name)
    print(f'wrote {OUT / name}')


def hollow(cls):
    return cls.startswith('perturbed')


def array(family):
    """(header, centres) of the arrangement arr000 of a family, rho_O = 0.2."""
    return rd.read_obstacles(DATA / 'figure1' / f'{family}_rho0.2_arr000.obs')


def trap_sites(family):
    """V traps of that arrangement for a grain of diameter 1 (data/figure1/v_traps.dat): obstacle i, obstacle j, x, y of the resting grain (y upwards, as in
    the obstacle file), and the number of V traps per obstacle."""
    rows = [r[1:] for r in rd.rows_of(DATA / 'figure1' / 'v_traps.dat') if r[0] == family]
    return np.array([r for r in rows if len(r) == 4], float).reshape(-1, 4), next(float(r[0]) for r in rows if len(r) == 1)


# ----------------------------------------------------------------------------- 1

def sketch(ax, PatchCollection, Circle):
    """The channel: obstacle band of one stealthy arrangement, its V traps and the paths of 40 non-interacting grains released together
    from the centre (data/figure1/sketch_paths.dat, written by make_sketch.sh; an illustration, not a measurement). The vertical axis is the
    depth y of the text: zero at the top of the band, increasing downwards. The simulator's y (band_bottom < y < band_top, upwards) and
    the file of the obstacles are converted with depth = band_top - y."""
    path = DATA / 'figure1' / 'sketch_paths.dat'
    hdr = {l[2:].split(':')[0]: float(l.split(':')[1]) for l in open(path) if l.startswith('# ') and ':' in l and 'frame' not in l}
    t = np.loadtxt(path)
    yb, yt, x0 = hdr['band_bottom'], hdr['band_top'], hdr['x0']
    h, xy = array('stealthy-chi0.3')
    Ly = float(h['Ly'])
    assert abs(yt - yb - Ly) < 1e-3                         # band_top - band_bottom = Ly: depth = Ly - y_file = band_top - y_sim
    W = 17.0
    top = -14.0
    m = np.abs(xy[:, 0] - x0) < W + 1
    ax.add_collection(PatchCollection([Circle((p[0] - x0, Ly - p[1]), float(h['R'])) for p in xy[m]], color=OBST, lw=0))
    sites, _ = trap_sites('stealthy-chi0.3')
    ins = np.abs(sites[:, 2] - x0) < W
    ax.plot(sites[ins, 2] - x0, Ly - sites[ins, 3], 'v', ms=3.6, mfc=TRAP, mec='k', mew=0.4, ls='none', zorder=5)
    for g in np.unique(t[:, 1]):
        q = t[t[:, 1] == g]
        q = q[np.argsort(q[:, 0])]
        jump = np.nonzero(np.abs(np.diff(q[:, 2])) > W)[0] + 1
        for seg in np.split(q, jump):
            ax.plot(seg[:, 2], yt - seg[:, 3], color=PATH, lw=0.3, alpha=0.5, zorder=3)
        last = q[-1]
        if last[3] > yb and abs(last[2]) < W:               # at rest inside the band at the end: trapped
            ax.plot(last[2], yt - last[3], 'o', ms=3.0, mfc='white', mec='k', mew=0.7, zorder=6)
    for d in (0, Ly):
        ax.axhline(d, color='0.4', lw=0.5, ls=':')
    ax.annotate('', xy=(0, -5), xytext=(0, -12), arrowprops=dict(arrowstyle='->', lw=0.8, color=S.INK))
    ax.text(1.0, -8.5, 'source', fontsize=6.5, va='center')
    ax.text(W - 0.5, Ly + 4, 'exit', fontsize=6.5, ha='right', va='center')
    ax.annotate('', xy=(-W + 1.8, 14), xytext=(-W + 1.8, 4), arrowprops=dict(arrowstyle='->', lw=0.6, color='0.3'))
    ax.text(-W + 3.2, 9, '$g$', fontsize=7, va='center')
    ax.set_xlim(-W, W)
    ax.set_ylim(yt, top)                                    # depth increases downwards
    ax.set_aspect('equal')
    ax.set_xticks([-10, 0, 10])
    ax.set_yticks([0, 25, 50, 75])
    ax.set_xlabel(r'$x-x_0$ ($d$)')
    ax.set_ylabel(r'depth $y$ ($d$)')
    ax.tick_params(top=False, right=False)
    S.label(ax, 'a')


def sketch_key(ax):
    """Key of panel (a), in the first cell of the second row of the right half of Fig. 1, next to panel (a)."""
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    hs = [Patch(fc=OBST, ec='none', label=r'obstacle ($R=0.2$)'),
          Line2D([], [], color=PATH, lw=0.9, label='path of a grain'),
          Line2D([], [], marker='v', ms=3.6, mfc=TRAP, mec='k', mew=0.4, ls='none', label='V trap'),
          Line2D([], [], marker='o', ms=3.5, mfc='white', mec='k', mew=0.7, ls='none', label='grain trapped at the end')]
    ax.axis('off')
    ax.legend(handles=hs, loc='center', fontsize=6.5, handlelength=1.4, labelspacing=0.7, title='Key to (a)', title_fontsize=6.5)


def fig1(plt):
    from matplotlib.collections import PatchCollection
    from matplotlib.patches import Circle
    names = {'lattice': 'triangular lattice', 'perturbed-matchv': 'perturbed lattice', 'stealthy-chi0.3': r'stealthy, $\chi=0.3$',
             'fluid': 'matched fluid', 'rsa': 'RSA'}
    fig = plt.figure(figsize=(S.TWO, 6.5))
    left, right = fig.subfigures(1, 2, width_ratios=[0.40, 1], wspace=0.01)
    sketch(left.subplots(), PatchCollection, Circle)
    gs = right.add_gridspec(3, 3, height_ratios=[0.8, 0.8, 1.0])
    tax = [right.add_subplot(gs[k // 3, k % 3]) for k in range(6)]
    bax = [right.add_subplot(gs[2, k]) for k in range(3)]
    W = 16.0
    slots = [0, 1, 2, 4, 5]                                 # (b)-(d) in the first row, (e)-(f) after the key, which sits next to (a)
    for k, f in enumerate(FIVE):
        ax = tax[slots[k]]
        h, xy = array(f)
        R = float(h['R'])
        x0, y0 = 0.5 * float(h['Lx']) - W / 2, 0.5 * float(h['Ly']) - W / 2
        m = (xy[:, 0] > x0 - 1) & (xy[:, 0] < x0 + W + 1) & (xy[:, 1] > y0 - 1) & (xy[:, 1] < y0 + W + 1)
        ax.add_collection(PatchCollection([Circle(p, R) for p in xy[m]], color=S.FAM[f][0], lw=0))
        if k == 0:
            ax.add_patch(Circle((x0 + 2.0, y0 + 2.0), 0.5, fc='none', ec='0.4', lw=0.6))
            ax.text(x0 + 2.9, y0 + 2.9, 'grain', fontsize=6.5, va='center', color='0.3')
        ax.set_xlim(x0, x0 + W)
        ax.set_ylim(y0, y0 + W)
        ax.set_aspect('equal')
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(f'({"bcdef"[k]}) {names[f]}', loc='left', fontsize=7.5)
    sketch_key(tax[3])
    D = DATA / 'fluid_control'
    gr, sk = np.loadtxt(D / 'gr.dat'), np.loadtxt(D / 'sk.dat')
    ax = bax[0]
    ks = sk[:, 0] > 0
    ax.loglog(sk[ks, 0], np.maximum(sk[ks, 1], 1e-30), color=S.STEALTHY, label=r'stealthy $\chi=0.3$')
    ax.loglog(sk[ks, 0], sk[ks, 2], color=S.FLUID, ls='--', label='matched fluid')
    ax.set_ylim(1e-3, 3)
    ax.set_xlabel(r'$k$ ($d^{-1}$)')
    ax.set_ylabel(r'$S(k)$')
    ax.legend(loc='upper left')
    S.label(ax, 'g')
    ax = bax[1]
    ax.plot(gr[:, 0], gr[:, 1], color=S.STEALTHY)
    ax.plot(gr[:, 0], gr[:, 2], color=S.FLUID, ls='--')
    ax.set_yscale('log')
    ax.set_ylim(5e-3, 2)
    ax.set_xlim(0, 6.7)
    ax.set_xlabel(r'$r$ ($d$)')
    ax.set_ylabel(r'$g(r)$')
    S.label(ax, 'h')
    ax = bax[2]
    t = rd.read_structure(DATA / 't1' / 'structure_rho0.2.txt')
    for f, (col, mk, lab) in S.FAM.items():
        v = t[f]
        ax.errorbar(v[0], v[4], xerr=v[1], yerr=v[5], marker=mk, ls='none', lw=0.6, ms=4.5, label=lab,
                    **S.mark(col, f.startswith('perturbed')))
    ax.set_xlabel(r'$w_1$ (distance to the lattice)')
    ax.set_ylabel(r'$\sigma_m$ (spread of hole radii)')
    ax.set_xlim(left=0)
    ax.set_ylim(bottom=0)
    ax.legend(loc='upper left', bbox_to_anchor=(0.0, 0.9), fontsize=5.5, handletextpad=0.3, labelspacing=0.25)
    S.label(ax, 'i')
    save(fig, 'fig1_system.pdf')
    plt.close(fig)


# ----------------------------------------------------------------------------- 2 and S5

def families():
    """Family means of the single-grain runs (data/t1/families.dat), one dict per density and family; `x_se` is the standard error of `x`."""
    names = ('rho family f_t f_t_se Deff Deff_se vy vy_se lx lx_se beta beta_se tex tex_se var var_se r70 r70_se w1 w0 sigma_m q99 r_c ntrap').split()
    return [dict(zip(names, r)) for r in rd.rows_of(DATA / 't1' / 'families.dat')]


def fig2(plt):
    t = families()
    fig, ax = plt.subplots(2, 3, figsize=(S.TWO, 10.2 * S.CM))
    cols = [('sigma_m', 'lx', r'spread of hole radii $\sigma_m$ ($d$)', r'dispersivity $\ell_x$ ($d$)'),
            ('ntrap', 'f_t', r'V traps per obstacle $n_{\mathrm{V}}$', r'trapped fraction $f_{\mathrm{t}}$'),
            ('ntrap', 'vy', r'V traps per obstacle $n_{\mathrm{V}}$', r'descent velocity $v_y$ ($\sqrt{gd}$)')]
    for i, rho in enumerate(('0.2', '0.1')):
        for j, (xk, yk, xl, yl) in enumerate(cols):
            a = ax[i, j]
            for r in t:
                if r['rho'] != rho:
                    continue
                col, mk, lab = S.FAM[r['family']]
                a.errorbar(float(r[xk]), float(r[yk]), yerr=float(r[yk + '_se']), marker=mk, ls='none', lw=0.7, ms=5,
                           label=lab, **S.mark(col, hollow(r['family'])))
            a.set_xlabel(xl)
            a.set_ylabel(yl)
            a.margins(0.07)
            S.label(a, 'abcdef'[3 * i + j], rf'$\rho_{{\mathrm{{O}}}}={rho}$')
    h, l = ax[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc='outside lower center', ncol=5, fontsize=7, columnspacing=1.2, handletextpad=0.3)
    save(fig, 'gm2_dispersion.pdf')


def figs5(plt):
    t = families()
    fig, ax = plt.subplots(1, 2, figsize=(13.0 * S.CM, 6.0 * S.CM))
    for a, rho, let in zip(ax, ('0.2', '0.1'), 'ab'):
        for r in t:
            if r['rho'] == rho:
                col, mk, lab = S.FAM[r['family']]
                a.errorbar(float(r['sigma_m']), float(r['f_t']), yerr=float(r['f_t_se']), marker=mk, ls='none', lw=0.7,
                           ms=5, label=lab, **S.mark(col, hollow(r['family'])))
        a.set_xlabel(r'spread of hole radii $\sigma_m$ ($d$)')
        a.set_ylabel(r'trapped fraction $f_{\mathrm{t}}$')
        a.margins(0.07)
        S.label(a, let, rf'$\rho_{{\mathrm{{O}}}}={rho}$')
    save(fig, 'gmS_trapped_sigma.pdf')


# ----------------------------------------------------------------------------- 3

def fig3(plt):
    W = {20: 20.42, 40: 39.76, 80: 79.52, 160: 160.1}
    g = rd.rows_of(DATA / 'lx_series' / 'gamma.txt')
    tr = rd.rows_of(DATA / 'lx_series' / 'traps.dat')
    rng = np.random.default_rng(3)
    fig, ax = plt.subplots(1, 3, figsize=(S.TWO, 6.0 * S.CM))
    panels = [('trapped_fraction', 'trapped fraction'), ('v_y_fit', 'descent velocity'), ('traps', 'V traps per obstacle')]
    for a, (obs, name), let in zip(ax, panels, 'abc'):
        top = []
        for cls, dx in (('stealthy', 0.96), ('fluid', 1.04)):
            col, mk, lab = CLS[cls]
            if obs == 'traps':
                p = []
                for L, x in W.items():
                    v = np.array([float(r[6]) for r in tr if int(r[0]) == L and r[1] == cls])
                    b = np.var(rng.choice(v, (4000, len(v))), axis=1, ddof=1)
                    p.append((x, v.var(ddof=1), *np.percentile(b, [2.5, 97.5])))
            else:
                p = [(float(r[2]), float(r[6]), float(r[7]), float(r[8])) for r in g
                     if r[0] == obs and r[1] == cls and r[2] != 'gamma']
            p = np.array(p)
            top.append(p[0, 1] * p[0, 0])
            a.errorbar(p[:, 0] * dx, p[:, 1], yerr=[p[:, 1] - p[:, 2], p[:, 3] - p[:, 1]], marker=mk, ls='none', lw=0.7,
                       ms=4.5, label=lab, **S.mark(col))
        x = np.array([17, 190])
        a.plot(x, np.mean(top) / x, color='0.4', lw=0.8, ls='--', label=r'$\propto L_x^{-1}$')
        a.set_xscale('log')
        a.set_yscale('log')
        a.set_xticks([20, 40, 80, 160], ['20', '40', '80', '160'])
        a.xaxis.minorticks_off()
        a.set_xlim(15, 215)
        a.set_xlabel(r'channel width $L_x/a$')
        a.set_ylabel(r'variance between arrays $\sigma_{\mathrm{b}}^2$')
        S.label(a, let, name)
    ax[0].legend(loc='lower left', fontsize=7)
    save(fig, 'gm3_widths.pdf')


# ----------------------------------------------------------------------------- 4

def fig4(plt):
    fig, ax = plt.subplots(2, 2, figsize=(S.TWO, 11.2 * S.CM))
    rk = {(r[1], r[2]): [float(x) for x in r[3:13]] for r in rd.rows_of(DATA / 'ac' / 'correlations.txt') if r[0] == 'rho_k'}
    for a, rho, let in zip(ax[0], ('0.2', '0.1'), 'ab'):
        a.axhline(0, color=S.GRID, lw=0.6)
        for f in ('lattice', 'perturbed-matchs', 'rsa', 'stealthy', 'fluid'):   # the fluid on top: it coincides with the stealthy
            col, mk, lab = CLS[f]
            a.plot(range(1, 11), rk[(f, rho)], marker=mk, ms=3.5 if f == 'fluid' else 5.5 if f == 'stealthy' else 4.5, lw=0.8, label=lab, **S.mark(col, hollow(f)))
        a.set_ylim(-0.07, 0.32)
        a.set_xticks(range(1, 11))
        a.set_xlabel(r'separation $k$ (collisions)')
        a.set_ylabel(r'step correlation $\rho_k$')
        S.label(a, let, rf'$\rho_{{\mathrm{{O}}}}={rho}$')
    ax[0, 0].legend(loc='upper right', fontsize=7)
    Iy = [r for r in rd.rows_of(DATA / 'x1' / 'mixing.txt') if r[0] == 'Iy']
    y = np.arange(5, 75, 5)
    for a, rho, let in zip(ax[1], ('0.2', '0.1'), 'cd'):
        for r in Iy:
            if r[2] != rho:
                continue
            v = [float(q) for q in r[3:]]
            if r[1] in ('lattice', 'stealthy', 'fluid', 'rsa'):
                col, mk, lab = CLS[r[1]]
                a.plot(y, v, marker=mk, ms=3.5 if r[1] == 'fluid' else 5.5 if r[1] == 'stealthy' else 4.5, lw=0.9, label=lab,
                       zorder=4 if r[1] == 'fluid' else 3, **S.mark(col))
            else:
                a.plot(y, v, color='0.7', lw=0.7, zorder=1)
        a.plot([], [], color='0.7', lw=0.7, label='other disordered arrays')
        a.set_yscale('log')
        a.set_ylim(0.025, 0.7)
        a.set_yticks([0.03, 0.1, 0.3], ['0.03', '0.1', '0.3'])
        a.yaxis.set_minor_formatter(plt.NullFormatter())
        a.set_xlabel(r'depth $y$ ($d$)')
        a.set_ylabel(r'segregation intensity $I$')
        S.label(a, let, rf'$\rho_{{\mathrm{{O}}}}={rho}$')
    ax[1, 0].legend(loc='upper right', fontsize=7)
    save(fig, 'gm4_memory.pdf')


# ----------------------------------------------------------------------------- 5

PHI = (0.003, 0.01, 0.03, 0.1)


def survey():
    """{(class, d', Phi): [arrays, T_inf, half-width, pile fraction, half-width]}, 95 %; Phi = 0: single grains (scripts/b1/survey.py)."""
    r = rd.rows_of(DATA / 'b1' / 'survey.tsv')
    return {(x[0], float(x[1]), float(x[2])): [float(v) for v in x[3:]] for x in r}


def fig5(plt):
    D = survey()
    fig, ax = plt.subplots(1, 5, figsize=(S.TWO, 6.6 * S.CM), sharey=True)
    for a, d, let in zip(ax, (1.0, 1.2, 1.4, 1.5), 'abcd'):
        for cls in ('stealthy', 'fluid', 'perturbed'):
            col, mk, lab = CLS[cls]
            v = np.array([D[(cls, d, p)] for p in PHI])
            a.errorbar(PHI, v[:, 1], yerr=v[:, 2], marker=mk, ms=4.5, lw=0.9, label=lab, **S.mark(col, hollow(cls)))
        T0 = np.mean([D[(c, d, 0.0)][1] for c in ('stealthy', 'fluid', 'perturbed')])
        a.axhline(T0, color='0.4', lw=0.8, ls='--', label='single grains')
        S.label(a, let, rf"$d'={d:g}$")
    a = ax[4]
    for d, g, mk in ((1.6, '0.55', 'o'), (1.8, '0.3', 's'), (1.9, '0', '^')):
        v = np.array([D[('tri', d, p)] for p in PHI])
        a.errorbar(PHI, v[:, 1], yerr=v[:, 2], marker=mk, ms=4.5, lw=0.9, **S.mark(g), label=rf"$d'={d:g}$")
    a.legend(loc='lower left', bbox_to_anchor=(0.0, 0.42), fontsize=7)
    S.label(a, 'e', 'lattice')
    for a in ax:
        a.set_xscale('log')
        a.set_xlim(0.002, 0.15)
        a.set_ylim(-0.03, 1.03)
        a.set_xticks([0.01, 0.1], ['0.01', '0.1'])
        a.set_xlabel(r'feed rate $\Phi$')
    ax[0].set_ylabel(r'steady transmission $T_\infty$')
    h, l = ax[0].get_legend_handles_labels()
    fig.legend(h, l, loc='outside lower center', ncol=4, fontsize=7)
    save(fig, 'gm5_transmission.pdf')


# ----------------------------------------------------------------------------- 6

def fig6(plt):
    """Final state of four dense runs (data/videos/final_state.npz, written by run_stage.sh videos)."""
    sys.path.insert(0, str(HERE.parent / 'videos'))
    import source_flow
    OUT.mkdir(parents=True, exist_ok=True)
    source_flow.still(DATA / 'videos' / 'final_state.npz', OUT / 'fig_ex_lastframe.png')
    print(f'wrote {OUT / "fig_ex_lastframe.png"}')


# ----------------------------------------------------------------------------- 7

def fig7(plt):
    D = survey()
    fig, ax = plt.subplots(1, 2, figsize=(13.0 * S.CM, 6.4 * S.CM), sharey=True)
    for cls in ('stealthy', 'fluid', 'perturbed'):
        col, mk, lab = CLS[cls]
        ds = (1.0, 1.2, 1.4, 1.5)
        v = np.array([D[(cls, d, 0.01)] for d in ds])
        ax[0].errorbar(ds, v[:, 3], yerr=v[:, 4], marker=mk, ms=5, lw=0.9, label=lab, **S.mark(col, hollow(cls)))
        v = np.array([D[(cls, 1.2, p)] for p in PHI])
        ax[1].errorbar(PHI, v[:, 3], yerr=v[:, 4], marker=mk, ms=5, lw=0.9, label=lab, **S.mark(col, hollow(cls)))
    ax[0].set_xlabel(r"grain diameter $d'$ ($d$)")
    ax[0].set_ylabel(r'pile fraction $\varphi_{\mathrm{p}}$')
    ax[0].set_ylim(0, 1)
    ax[0].set_xticks([1.0, 1.2, 1.4, 1.5])
    ax[0].margins(x=0.06)
    ax[0].legend(loc='upper left', fontsize=7)
    ax[1].set_xscale('log')
    ax[1].set_xlim(0.002, 0.15)
    ax[1].set_xticks([0.01, 0.1], ['0.01', '0.1'])
    ax[1].set_xlabel(r'feed rate $\Phi$')
    S.label(ax[0], 'a', r'$\Phi=0.01$')
    S.label(ax[1], 'b', r"$d'=1.2$")
    save(fig, 'gm7_piles.pdf')


# ----------------------------------------------------------------------------- 8

def fig8(plt):
    A = rd.read_dense_rows(DATA / 'dense_flow' / 'arrangements.dat')

    def cl(c, phi=0.01):
        r = [q for q in A if q[1] == c and float(q[3]) == phi]
        return rd.mean_ci([q[4] for q in r]), rd.mean_ci([q[6] for q in r]), rd.mean_ci([q[7] for q in r])
    fig, ax = plt.subplots(1, 3, figsize=(S.TWO, 7.8 * S.CM), sharey=True)
    a = ax[0]
    for c in ('stealthy', 'fluid'):
        (m, h), _, _ = cl(c)
        col, _, lab = CLS[c]
        a.axhspan(m - h, m + h, color=col, alpha=0.25, lw=0)
        a.axhline(m, color=col, lw=0.8)
        a.text(29, m + h + 0.006 if c == 'fluid' else m - h - 0.008, 'matched fluid' if c == 'fluid' else 'stealthy',
               color=col, fontsize=7, ha='right', va='bottom' if c == 'fluid' else 'top')
    p = [(L, *cl(c)[0]) for c, L in (('lr2.5', 2.5), ('lr5', 5), ('lr20', 20))]
    p = np.array(p)
    a.errorbar(p[:, 0], p[:, 1], yerr=p[:, 2], marker='h', ms=5.5, lw=0.9, **S.mark(NOISE))
    a.set_xscale('log')
    a.set_xticks([2.5, 5, 10, 20], ['2.5', '5', '10', '20'])
    a.xaxis.minorticks_off()
    a.set_xlim(2, 30)
    a.set_xlabel(r'length $L/a$ above which $S(k)$ is raised')
    a.set_ylabel(r'pile fraction $\varphi_{\mathrm{p}}$')
    S.label(a, 'a')
    # classes built from the fluid: open circles (n_b moved), triangles (phi_3 moved)
    b = ax[1]
    for c, mk, fc, col, lab in (('fluid', 'o', S.FLUID, S.FLUID, 'matched fluid'), ('stealthy', 'D', S.STEALTHY, S.STEALTHY, r'stealthy, $\chi=0.3$'),
                                ('blo', 'o', 'white', S.FLUID, r'fluid, $n_{\mathrm{b}}$ modified'), ('bhi', 'o', 'white', S.FLUID, None),
                                ('tlo', '^', 'white', MODIFIED, r'fluid, $n_{\mathrm{b}}$ and $\varphi_3$ modified'), ('thi', '^', 'white', MODIFIED, None),
                                ('lr2.5', 'h', NOISE, NOISE, r'stealthy, $S(k)$ raised'), ('lr5', 'h', NOISE, NOISE, None),
                                ('lr20', 'h', NOISE, NOISE, None)):
        (m, h), (x, hx), _ = cl(c)
        b.errorbar(x, m, xerr=hx, yerr=h, marker=mk, ms=5.5, lw=0.8, ls='none', label=lab, **S.mark(col, fc == 'white'))
    de = {(r[1], r[2]): float(r[5]) for r in rd.rows_of(DATA / 'local' / 'descriptors.txt') if r[0] == 'B1' and r[1] == 'perturbed'}
    ou = [float(r[6]) for r in rd.rows_of(DATA / 'local' / 'outcomes.txt') if r[0] == 'B1' and r[1] == 'perturbed' and float(r[3]) == 0.01]
    (m, h), (x, hx) = rd.mean_ci(ou), rd.mean_ci(list(de.values()))
    b.errorbar(x, m, xerr=hx, yerr=h, marker='s', ms=5.5, lw=0.8, ls='none', label='perturbed lattice', **S.mark(S.PERTURBED, True))
    b.set_xscale('log')
    b.set_xticks([0.05, 0.1, 0.2, 0.5, 1], ['0.05', '0.1', '0.2', '0.5', '1'])
    b.xaxis.set_minor_formatter(plt.NullFormatter())
    b.set_xlim(0.045, 1.2)
    b.set_xlabel(r'passages closed per trapped grain $n_{\mathrm{b}}$')
    S.label(b, 'b')
    c3 = ax[2]
    for c, mk, fc, col in (('stealthy', 'D', S.STEALTHY, S.STEALTHY), ('tlo', '^', 'white', MODIFIED), ('blo', 'o', 'white', S.FLUID), ('thi', '^', 'white', MODIFIED)):
        (m, h), _, (x, hx) = cl(c)
        c3.errorbar(x, m, xerr=hx, yerr=h, marker=mk, ms=5.5, lw=0.8, ls='none', **S.mark(col, fc == 'white'))
    c3.set_xlabel(r'fraction of traps with a third obstacle $\varphi_3$')
    c3.set_xlim(0, 0.19)
    S.label(c3, 'c', r'$n_{\mathrm{b}}\simeq0.06$')
    a.set_ylim(0.11, 0.5)
    h, l = b.get_legend_handles_labels()
    fig.legend(h, l, loc='outside lower center', ncol=3, fontsize=7, columnspacing=1.4, handletextpad=0.3)
    save(fig, 'gm8_origin.pdf')


# ----------------------------------------------------------------------------- S1

def figs1(plt):
    """Drift velocity against d_eff (their Fig. 3) and the transient of their Fig. 4 inset, with every contact pair placed by its
    velocity and its spreading over the experiment (data/g1_bruno2003). Their points are read from $HG_BRUNO_DATA when present."""
    D = DATA / 'g1_bruno2003'
    B = hgpaths.BRUNO_DATA
    have3, have4 = (B / 'bruno2003_fig3.dat').exists(), (B / 'bruno2003_fig4.dat').exists()
    if not (have3 and have4):
        print(f'notice: the digitised points of Bruno et al. (bruno2003_fig3.dat, bruno2003_fig4.dat) are not in {B}; '
              'figure S1 shows the Box2D results alone (see data/g1_bruno2003/README.md)')
    tab = {}
    for r in rd.rows_of(D / 'g1_box2d_table.dat'):
        L = float(r[1].split('_')[0][1:])
        tab.setdefault(r[0], []).append((L, float(r[4]), float(r[5]), float(r[7])))
    fig, (ax, bx, cx) = plt.subplots(1, 3, figsize=(S.TWO, 5.6 * S.CM))
    if have3:
        f3 = rd.rows_of(B / 'bruno2003_fig3.dat')
        cur = np.array([[float(x), float(v)] for k, _, x, v in f3 if k == 'curve'])
        ax.plot(cur[:, 0], cur[:, 1], color=S.INK, lw=0.8, label='Ref., curve')
        for k, mk, lab in (('exp', '*', 'Ref., experiment'), ('sim', 'o', 'Ref., simulation')):
            pts = np.array([[float(L), float(x), float(v)] for kk, L, x, v in f3 if kk == k and float(x) > 0.01])
            ax.plot(pts[:, 1], pts[:, 2], mk, color=S.INK, mfc='none' if k == 'sim' else S.INK, alpha=0.8, ms=5 if k == 'exp' else 4,
                    mew=0.7, ls='none', label=lab)
    prod = np.array(tab['e0.5_mu0.3'])
    sweep = [np.array(tab[k]) for k in tab if k not in ('e0.1_mu0.3', 'e0.95_mu0.19')]
    lo, hi = np.min([s[:, 2] for s in sweep], axis=0), np.max([s[:, 2] for s in sweep], axis=0)
    for L, mk in ((5.4, 'D'), (2.7, 's')):
        m = prod[:, 0] == L
        ax.vlines(prod[m, 1], lo[m], hi[m], color=S.STEALTHY, lw=0.7, alpha=0.6)
        ax.plot(prod[m, 1], prod[m, 2], mk, ms=4, ls='none', **S.mark(S.STEALTHY),
                label=rf'Box2D, $L={L:g}$ cm')
    ax.set_xlim(0, 0.6)
    ax.set_ylim(0.2, 1.4)
    ax.set_xlabel(r'$d_{\mathrm{eff}}$')
    ax.set_ylabel(r'$v^*=\langle v_y\rangle/\sqrt{2gL}$')
    ax.legend(loc='upper right', fontsize=5.8)
    S.label(ax, 'a')

    curves = {}
    for c, t, y, v in rd.rows_of(D / 'g1_transient_curves.dat'):
        curves.setdefault(c, []).append((float(y), float(v)))
    for key, col, ls, lab in (('e0.5_mu0.3', S.STEALTHY, '-', r'Box2D, $e=0.5$, $\mu=0.3$'),
                              ('ev_en0.35_et0.7', S.FLUID, '--', r'Ref. model, our geometry')):
        c = np.array(curves[key])
        bx.plot(c[:, 0], c[:, 1], ls, color=col, lw=1.0, label=lab)
    if have4:
        f4 = rd.rows_of(B / 'bruno2003_fig4.dat')
        exp = np.array([[float(t), float(v), float(y)] for k, t, v, y in f4 if k == 'exp'])
        bx.plot(exp[:, 2], exp[:, 1], 'o', mfc='white', mec=S.INK, ms=3.5, mew=0.7, ls='none', label='Ref., experiment')
    bx.set_xlim(0, 65)
    bx.set_ylim(0, 450)
    bx.set_xlabel(r'distance fallen $y$ (cm)')
    bx.set_ylabel(r'$\langle\Delta x^2\rangle$ (cm$^2$)')
    bx.legend(loc='upper left', fontsize=5.8)
    S.label(bx, 'b', r'$L=5.4$ cm, $d=1$ cm')

    vexp = 0.578
    for r in rd.rows_of(D / 'g1_transient.dat'):
        key, vy, ry, rlo, rhi = r[0], float(r[1]), float(r[6]), float(r[7]), float(r[8])
        ev = key.startswith('ev_')
        if ry > 3:
            continue
        col = S.FLUID if ev else S.STEALTHY
        cx.errorbar(vy / vexp, ry, [[ry - rlo], [rhi - ry]], fmt='o', ms=4, lw=0.7, **S.mark(col, ev))
        off = {'e0.5_mu0.3': (6, -3), 'e0.35_mu0': (4, 4), 'ev_en0.35_et0.7': (-52, -9)}
        if key in off:
            lab = {'e0.5_mu0.3': 'reference pair', 'e0.35_mu0': r'$\mu=0$', 'ev_en0.35_et0.7': 'Ref. coefficients'}[key]
            cx.annotate(lab, (vy / vexp, ry), xytext=off[key], textcoords='offset points', fontsize=5.5, color=col)
    cx.axhline(1, color=S.GRID, lw=0.6)
    cx.axvline(1, color=S.GRID, lw=0.6)
    cx.set_xlim(0.6, 1.6)
    cx.set_ylim(0.4, 2.2)
    cx.set_xlabel(r'$v^*/v^*_{\mathrm{exp}}$')
    cx.set_ylabel(r'$\langle\Delta x^2\rangle/\langle\Delta x^2\rangle_{\mathrm{exp}}$, equal $y$')
    cx.legend(handles=[plt.Line2D([], [], color=S.STEALTHY, marker='o', ls='none', ms=3, label=r'Box2D, $e/\mu$'),
                       plt.Line2D([], [], color=S.FLUID, marker='o', mfc='white', ls='none', ms=3,
                                  label=r'Ref. model, $e_n/e_t$')], loc='lower left', fontsize=5.8)
    S.label(cx, 'c')
    save(fig, 'figS1_contact.pdf')
    plt.close(fig)


# ----------------------------------------------------------------------------- S2

def figs2(plt):
    """Exit distribution in the Galton board of Keppler, Bercesi and Toth (2026), measured (their Table 1) and simulated with the base configuration
    (data/keppler/profile.tsv: percentage per bin; standard errors over the 10 repetitions of each)."""
    b, e, se, s, ss = np.loadtxt(DATA / 'keppler' / 'profile.tsv')[:, :5].T
    with plt.rc_context(PLAIN):
        fig, axs = plt.subplots(2, 1, figsize=(S.ONE, 8.0 * S.CM), sharex=True, gridspec_kw={'height_ratios': [2, 1]})
        ax = axs[0]
        ax.errorbar(b - 0.12, e, yerr=se, fmt='o', ms=4.5, **S.mark('k'), label='experiment (Table 1)')
        ax.errorbar(b + 0.12, s, yerr=ss, fmt='s', ms=4.5, **S.mark(S.STEALTHY, True), label='simulation')
        ax.set_ylabel('grains per bin (%)')
        ax.set_ylim(0, 13.8)
        ax.legend(loc='upper left', handlelength=1.2)
        S.label(ax, 'a')
        ax = axs[1]
        ax.errorbar(b, s - e, yerr=np.hypot(se, ss), fmt='s', color=S.STEALTHY, ms=3)
        ax.axhline(0, color='0.5', lw=0.6, ls=':')
        ax.set_ylim(-1.6, 2.6)
        ax.set_xlim(0.3, 16.7)
        ax.set_xlabel('bin')
        ax.set_ylabel(r'sim. $-$ exp. (pp)')
        ax.set_xticks([1, 4, 7, 10, 13, 16])
        S.label(ax, 'b')
        save(fig, 'figS_keppler.pdf')


# ----------------------------------------------------------------------------- S3

def figs3(plt):
    """Fitted pair potential of the matched fluid and the potential of mean force of the stealthy pattern, both densities
    (data/fluid_control/fluid_rho*_chi0.3.pot; make_fluid interpolates u linearly between bin centres)."""
    fig, axs = plt.subplots(1, 2, figsize=(S.TWO, 5.2 * S.CM), sharey=True)
    for x, rho, letter in ((axs[0], 0.2, 'a'), (axs[1], 0.1, 'b')):
        h, t = rd.read_potential(DATA / 'fluid_control' / f'fluid_rho{rho:g}_chi0.3.pot')
        dr, rcore, rc, R = (float(h[k]) for k in ('dr', 'r_core', 'r_cut', 'R'))
        a = rho ** -0.5
        rmid = t[:, 0] + dr / 2
        ok = rmid > rcore
        pmf = np.where(t[:, 2] > 0, -np.log(np.where(t[:, 2] > 0, t[:, 2], 1)), np.nan)
        x.axvspan(0, rcore / a, color='0.9', lw=0)
        x.axhline(0, color=S.GRID, lw=0.5)
        x.plot(rmid[ok] / a, t[ok, 1], color=S.FLUID, lw=1.0, label=r'fitted $u(r)$, matched fluid')
        x.plot(rmid[ok] / a, pmf[ok], '--', color=S.STEALTHY, lw=0.9, label=r'$-\ln g(r)$, stealthy $\chi=0.3$')
        x.axvline((2 * R + 1) / a, color=S.GRID, lw=0.5, ls=':')
        x.text((2 * R + 1) / a, 0.97, r' $2R+d$', transform=x.get_xaxis_transform(), fontsize=6.5, va='top')
        x.set_xlim(0, rc / a * 1.04)
        x.set_xlabel(r'$r/a$')
        S.label(x, letter, rf'$\rho_{{\mathrm{{O}}}}={rho:g}$')
    axs[0].set_ylabel(r'$u/kT$')
    axs[0].legend(loc='upper right')
    save(fig, 'figS2_fluid_potential.pdf')
    plt.close(fig)


# ----------------------------------------------------------------------------- S4

def descriptors(family):
    """Holes and V traps of one arrangement, with the definitions of the paper (scripts/topology/alpha_persistence.py, as in
    scripts/t1/make_arrays.py: holes farther than 3 d from the open edges). Returns the H1 points (birth, death, x, y of the largest empty
    disc) of the periodic array, those inside the 3 d margin, the points of the diagram matched to a copy of the lattice point in the
    optimal W_2 matching, w_1, sigma_m, and the V traps."""
    sys.path.insert(0, str(HERE.parent / 'topology'))
    import alpha_persistence as ap
    h, P = array(family)
    Lx, Ly = float(h['Lx']), float(h['Ly'])
    h0, h1 = ap.periodic_persistence(P, Lx)
    inner = (h1[:, 3] >= 3) & (h1[:, 3] <= Ly - 3)
    w = h1[inner]
    rho = len(P) / (Lx * Ly)
    n = rho * Lx * (Ly - 6)
    _, x1 = ap.lattice_points(rho)
    w1 = float(np.sqrt(ap.lattice_w2(w[:, :2], x1, round(2 * n)) / n))
    # the points of the diagram that the optimal matching sends to a copy of the lattice point (the others go to the diagonal):
    # the largest positive gains, at most 2n of them (alpha_persistence.lattice_w2)
    cd = ap._diag(w[:, :2], np.inf) ** 2
    c0 = ap._diag(x1[None, :], np.inf)[0] ** 2
    gain = cd + c0 - ap._cost(w[:, :2], x1, np.inf) ** 2
    order = np.argsort(-gain)
    matched = order[:min(round(2 * n), int((gain > 0).sum()))]
    sites, per_obstacle = trap_sites(family)
    return dict(P=P, Lx=Lx, Ly=Ly, h1=h1, w=w, x1=x1, matched=matched, w1=w1, sigma_m=float(w[:, 1].std()), sites=sites,
                traps=per_obstacle, h=h)


def figs4(plt):
    """Descriptors of local structure on the arrangement arr000 of five families at rho_O = 0.2, the same as Fig. 1(b-f):
    rows are w_1 (persistence diagram against the lattice point), sigma_m (largest empty discs and their radii) and V traps."""
    from matplotlib.collections import PatchCollection
    from matplotlib.patches import Circle
    names = {'lattice': 'triangular lattice', 'perturbed-matchv': 'perturbed (traps)', 'stealthy-chi0.3': r'stealthy, $\chi=0.3$',
             'fluid': 'matched fluid', 'rsa': 'RSA'}
    tab = rd.read_structure(DATA / 't1' / 'structure_rho0.2.txt')        # family means (w1, sigma_m, V traps)
    ITAB = {'w1': 0, 'sigma_m': 4, 'v_traps': 10}                        # columns of structure_rho0.2.txt after M: mean at 2*i
    fig = plt.figure(figsize=(S.TWO, 7.0))
    gs = fig.add_gridspec(8, 5, height_ratios=[0.16, 1.0, 0.16, 1.0, 0.8, 0.16, 1.0, 0.1])
    W = 18.0
    ax_diag = [fig.add_subplot(gs[1, k]) for k in range(5)]
    ax_hole = [fig.add_subplot(gs[3, k]) for k in range(5)]
    ax_hist = [fig.add_subplot(gs[4, k]) for k in range(5)]
    ax_trap = [fig.add_subplot(gs[6, k]) for k in range(5)]
    strip = {}
    for r, text in ((0, r'(a) $w_1$: holes of the array in the (birth, death) plane; grey lines join a sample of them to the lattice point (+), '
                        r'the matching that defines $W_2$'),
                    (2, r'(b) $\sigma_m$: largest empty disc of each hole (colour: its radius); (c) distribution of the radii, bar: mean $\pm\,\sigma_m$'),
                    (5, r'(d) V traps: pair of obstacles closer than $2R+d$ (dark) and the resting grain at their upper contact point '
                        r'(ring, diameter $d$)')):
        ax = fig.add_subplot(gs[r, :])
        ax.axis('off')
        ax.text(0, 0.1, text, fontsize=7, va='bottom', ha='left', transform=ax.transAxes)
        strip[r] = ax
    cmap = plt.get_cmap('viridis')
    norm = plt.Normalize(0.8, 2.2)
    cax = strip[2].inset_axes([0.78, 0.0, 0.2, 0.3])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation='horizontal', extend='both')
    cb.set_label('death radius ($d$)', fontsize=6, labelpad=1)
    cb.ax.tick_params(labelsize=6, length=2)
    cb.ax.xaxis.set_label_position('top')
    cb.ax.set_xticks([1, 1.5, 2])
    for k, f in enumerate(FIVE):
        col = S.FAM[f][0]
        D = descriptors(f)
        tv = tab[f]
        R = float(D['h']['R'])
        x0, y0 = 0.5 * D['Lx'] - W / 2, 0.5 * D['Ly'] - W / 2
        # --- (a) persistence diagram
        ax = ax_diag[k]
        w = D['w']
        ax.plot([0, 3], [0, 3], color='0.5', lw=0.5)
        rng = np.random.default_rng(7)
        pick = rng.choice(D['matched'], size=min(60, len(D['matched'])), replace=False)
        for b, d in w[pick, :2]:
            ax.plot([b, D['x1'][0]], [d, D['x1'][1]], color='k', lw=0.35, alpha=0.7, zorder=3)
        ax.plot(w[:, 0], w[:, 1], '.', color=col, ms=1.4, mew=0, alpha=0.5, zorder=2)
        ax.plot(*D['x1'], marker='P', ms=5.0, mfc='k', mec='white', mew=0.5, zorder=4)
        ax.set_xlim(0.3, 2.7)
        ax.set_ylim(0.3, 2.7)
        ax.set_aspect('equal')
        ax.set_xlabel('birth radius ($d$)')
        if k == 0:
            ax.set_ylabel('death radius ($d$)')
        else:
            ax.set_yticklabels([])
        ax.set_title(names[f], fontsize=7.5)
        nout = int((w[:, 1] > 2.7).sum())
        ax.text(0.97, 0.04, f'$w_1={tv[ITAB["w1"]]:.3f}$\n' + f'(shown: {D["w1"]:.3f})' + (f'\n{nout} points above' if nout else ''),
                transform=ax.transAxes, ha='right', va='bottom', fontsize=6.0, linespacing=1.15)
        # --- (b) largest empty discs
        ax = ax_hole[k]
        h1 = D['h1']
        mk = (h1[:, 2] > x0 - 2) & (h1[:, 2] < x0 + W + 2) & (h1[:, 3] > y0 - 2) & (h1[:, 3] < y0 + W + 2)
        ax.add_collection(PatchCollection([Circle((a, b), c) for a, b, c in h1[mk][:, [2, 3, 1]]], facecolor='none',
                                          edgecolors=cmap(norm(h1[mk][:, 1])), linewidths=0.35, zorder=1))
        P = D['P']
        m = (P[:, 0] > x0 - 1) & (P[:, 0] < x0 + W + 1) & (P[:, 1] > y0 - 1) & (P[:, 1] < y0 + W + 1)
        ax.add_collection(PatchCollection([Circle(p, R) for p in P[m]], color='0.2', lw=0, zorder=2))
        ax.set_xlim(x0, x0 + W)
        ax.set_ylim(y0, y0 + W)
        ax.set_aspect('equal')
        ax.set_xticks([])
        ax.set_yticks([])
        # --- (c) distribution of the death radii
        ax = ax_hist[k]
        rr = w[:, 1]
        bins = np.arange(0.5, 3.0001, 0.05)
        cnt, _ = np.histogram(rr, bins)
        ax.bar(bins[:-1], cnt / len(rr), width=0.05, align='edge', color=col, lw=0)
        ax.set_xlim(0.5, 3.0)
        ax.set_ylim(0, 0.2)
        if cnt.max() / len(rr) > 0.2:
            ax.text(rr.mean() + 0.1, 0.09, f'{cnt.max() / len(rr):.0%} of holes\n(bar cut)', fontsize=6, va='center', ha='left')
        sm = D['sigma_m']
        ax.annotate('', xy=(rr.mean() - sm, 0.12), xytext=(rr.mean() + sm, 0.12), arrowprops=dict(arrowstyle='|-|', lw=0.7, color='k', mutation_scale=3))
        ax.set_xlabel('death radius ($d$)')
        if k == 0:
            ax.set_ylabel('fraction of holes')
        else:
            ax.set_yticklabels([])
        ax.text(0.97, 0.95, f'$\\sigma_m={tv[ITAB["sigma_m"]]:.3f}$\n(shown: {sm:.3f})', transform=ax.transAxes, ha='right', va='top',
                fontsize=6.0, linespacing=1.15)
        # --- (d) V traps
        ax = ax_trap[k]
        ax.add_collection(PatchCollection([Circle(p, R) for p in P[m]], color='0.78', lw=0, zorder=1))
        s = D['sites']
        ins = (s[:, 2] > x0 - 1) & (s[:, 2] < x0 + W + 1) & (s[:, 3] > y0 - 1) & (s[:, 3] < y0 + W + 1)
        pair = np.unique(s[ins][:, :2].astype(int))
        ax.add_collection(PatchCollection([Circle(P[i], R) for i in pair], color='k', lw=0, zorder=3))
        for a, b in s[ins][:, 2:]:
            ax.add_patch(Circle((a, b), 0.5, fc=TRAP, alpha=0.6, ec='k', lw=0.6, zorder=4))
        ax.set_xlim(x0, x0 + W)
        ax.set_ylim(y0, y0 + W)
        ax.set_aspect('equal')
        ax.set_xticks([])
        ax.set_yticks([])
        ax.text(0.5, -0.03, f'V traps per obstacle: {tv[ITAB["v_traps"]]:.3f}\n(shown: {D["traps"]:.3f}; {int(ins.sum())} in the window)',
                transform=ax.transAxes, ha='center', va='top', fontsize=6.0, linespacing=1.15)
    save(fig, 'fig_descriptors.pdf')
    plt.close(fig)


# ----------------------------------------------------------------------------- S6

def figs6(plt):
    width, gamma = rd.read_gamma(DATA / 'lx_series' / 'gamma.txt')
    panels = [('reached@70', r'reach $y=70$'), ('trapped_fraction', 'trapped fraction'), ('v_y_fit', r'$v_y$'),
              ('t_exit_mean', r'$\langle t_{\mathrm{exit}}\rangle$'), ('D_eff', r'$D_{\mathrm{eff}}$'),
              ('var_dx@70', r'$\sigma^2_x(y=70)$')]
    a = 0.2 ** -0.5
    fig, axes = plt.subplots(2, 3, figsize=(S.TWO, 9.6 * S.CM))
    for ax, (obs, name), letter in zip(axes.flat, panels, 'abcdef'):
        for cls, col, mk, dx in (('stealthy', S.STEALTHY, 'o', 0.97), ('fluid', S.FLUID, 's', 1.03)):
            w = width[(obs, cls)]
            q, vb, lo, hi = w[:, 0], w[:, 4], w[:, 5], w[:, 6]
            L = q * a
            g = gamma[(obs, cls)]
            ax.errorbar(q * dx, L * vb, [L * (vb - lo), L * (hi - vb)], marker=mk, ls='none', lw=0.7, **S.mark(col),
                        label=f'{cls}, $\\gamma={g[0]:.2f}$ [{g[1]:.2f}, {g[2]:.2f}]')
        ax.set_xscale('log')
        ax.set_xticks([20, 40, 80, 160], ['20', '40', '80', '160'])
        ax.minorticks_off()
        ax.set_ylim(0, 1.5 * ax.get_ylim()[1])
        ax.set_xlabel(r'$L_x/a$')
        ax.set_ylabel(r'$L_x\,\sigma_b^2$')
        ax.set_title(f'({letter}) {name}', loc='left')
        ax.legend(loc='upper left', fontsize=6)
    save(fig, 'fig3_self_averaging.pdf')
    plt.close(fig)


# ----------------------------------------------------------------------------- S7

def figs7(plt):
    H = rd.read_exit_hist(DATA / 's1' / 'exit_hist.dat')
    C = 0.5 * (rd.EDGES[:-1] + rd.EDGES[1:])
    fig, ax = plt.subplots(1, 4, figsize=(S.TWO, 5.6 * S.CM))
    cases = [('stealthy', 0.4, 1.2, 'stealthy'), ('tri', 0.4, 1.8, 'triangular lattice'), ('eps0.25', 1.2, 1.7, r'shifted rows, $\varepsilon=0.25$'),
             ('eps0.4', 1.6, 1.8, r'shifted rows, $\varepsilon=0.4$')]
    for a, (cls, d1, d2, title), let in zip(ax, cases, 'abcd'):
        f1, f2 = rd.density(H[(cls, d1)]), rd.density(H[(cls, d2)])
        a.fill_between(C, np.minimum(f1, f2), color='0.85', lw=0)
        a.plot(C, f1, color=S.INK, lw=0.9, alpha=0.8, label=f"$d'={d1:g}$")
        a.plot(C, f2, color='#c4483e', lw=0.9, alpha=0.8, ls='--', label=f"$d'={d2:g}$")
        a.set_xlim(-60, 60 if not cls.startswith('eps') else 45)
        a.set_ylim(0, 1.45 * max(f1.max(), f2.max()))
        a.set_xlabel(r'$\Delta x$ ($d$)')
        a.legend(loc='upper right', fontsize=7)
        S.label(a, let, title)
    ax[0].set_ylabel('probability density')
    save(fig, 'gmS_exit_width.pdf')


# ----------------------------------------------------------------------------- S8

def figs8(plt):
    D = DATA / 't2'
    fig, axes = plt.subplots(2, 3, figsize=(S.TWO, 10.4 * S.CM))
    B = np.array([[float(x) for x in r] for r in rd.read_table(D / 'by_barrier.txt')])
    x = 0.5 * (B[:, 0] + np.minimum(B[:, 1], 0.6))
    x[-1] = 0.5
    ticks = ([0, 0.1, 0.2, 0.3, 0.4, 0.5], ['0', '0.1', '0.2', '0.3', '0.4', '>0.4'])
    ax = axes[0, 0]
    for cls, col, (i, j, k) in (('stealthy', S.STEALTHY, (7, 8, 9)), ('fluid', S.FLUID, (10, 11, 12))):
        ax.errorbar(x, B[:, i], yerr=[B[:, i] - B[:, j], B[:, k] - B[:, i]], marker='D' if cls == 'stealthy' else 'o', ms=4.5, label=cls,
                    **S.mark(col))
    ax.set_yscale('log')
    ax.set_xlabel(r'trap depth ($d$)')
    ax.set_ylabel('capture per passing grain')
    ax.legend(loc='lower right')
    ax = axes[0, 1]
    ax.axhline(1, color=S.GRID, lw=0.6)
    ax.errorbar(x - 0.006, B[:, 13], yerr=[B[:, 13] - B[:, 14], B[:, 15] - B[:, 13]], fmt='o', mfc='none', color='0.55',
                lw=0.7, label='crude')
    ax.errorbar(x + 0.006, B[:, 16], yerr=[B[:, 16] - B[:, 17], B[:, 18] - B[:, 16]], fmt='o', lw=0.7, **S.mark(S.INK),
                label='adjusted')
    ax.set_xlabel(r'trap depth ($d$)')
    ax.set_ylabel('fluid / stealthy')
    ax.legend(loc='upper right')
    for ax in axes[0, :2]:
        ax.set_xticks(*ticks)
    ax = axes[0, 2]
    p1, p2 = D / 'barrier_capture_confirm.txt', D / 'arrival_confirm.txt'
    m1 = {}
    for line in open(p1):
        if not line.startswith('#'):
            f = line.split()
            m1[f[0]] = tuple(float(v) for v in f[1:4])
    items = [('per trap', None),
             ('width', m1['width']),
             ('+ shape, surroundings', m1['width+shape+surroundings+neighbours']),
             ('+ depth', m1['width+shape+surroundings+neighbours+barrier']),
             (r'per visit ($L_x/a=80$)', None),
             ('captures per grain', rd.ratio_line(p2, 'captures/grain')),
             ('visits per grain', rd.ratio_line(p2, 'visits/grain')),
             ('captures per visit', rd.ratio_line(p2, 'T2c class ratio M0 (trap variables)')),
             ('+ arrival E, $\\varphi$', rd.ratio_line(p2, 'T2c class ratio M1 (+ arrival bins)'))]
    ax.axvline(1, color=S.GRID, lw=0.6)
    yt, yl = [], []
    for i, (name, r) in enumerate(items):
        if r is None:
            ax.text(0.981, -i, name, fontsize=7, fontstyle='italic', va='center')
            continue
        ax.errorbar(r[0], -i, xerr=[[r[0] - r[1]], [r[2] - r[0]]], fmt='o', lw=0.7, color=S.INK if i in (3, 8) else '0.5')
        yt.append(-i)
        yl.append(name)
    ax.set_yticks(yt, yl, fontsize=6.5)
    ax.tick_params(axis='y', which='both', right=False)
    ax.set_xlabel('fluid / stealthy')
    ax.set_xlim(0.98, 1.09)
    ax.set_ylim(-len(items) + 0.4, 0.6)
    A = rd.read_table(D / 'by_arrival.txt')
    for var, axr in (('E', axes[1, 1]), ('phi', axes[1, 2])):
        R = np.array([[float(v) for v in r[2:]] for r in A if r[0] == var])
        xm = R[:, 2]
        if var == 'E':
            ax = axes[1, 0]
            for cls, col, (i, j, k) in (('stealthy', S.STEALTHY, (5, 6, 7)), ('fluid', S.FLUID, (8, 9, 10))):
                ax.errorbar(xm, R[:, i], yerr=[R[:, i] - R[:, j], R[:, k] - R[:, i]], marker='D' if cls == 'stealthy' else 'o', ms=4.5,
                            label=cls, **S.mark(col))
            ax.set_yscale('log')
            ax.set_xlabel(r'arrival energy $E$ ($mgd$)')
            ax.set_ylabel('captures per visit')
            ax.legend(loc='upper right')
        axr.axhline(1, color=S.GRID, lw=0.6)
        axr.errorbar(xm, R[:, 11], yerr=[R[:, 11] - R[:, 12], R[:, 13] - R[:, 11]], fmt='o', color=S.INK, lw=0.7)
        axr.set_ylabel('fluid / stealthy')
        axr.set_xlabel(r'arrival energy $E$ ($mgd$)' if var == 'E' else r'arrival angle $\varphi$ (deg)')
    for ax, t in zip(axes.flat, 'abcdef'):
        S.label(ax, t)
    save(fig, 'fig4_t2.pdf')
    plt.close(fig)


# ----------------------------------------------------------------------------- S9

def figs9(plt):
    """Pile fraction of the stealthy pattern and its matched fluid against grain size, and their differences at four feed rates (12 arrays per type, 95 %
    Welch intervals; data/b1/size_dependence.tsv)."""
    d = np.genfromtxt(DATA / 'b1' / 'size_dependence.tsv', names=True, delimiter='\t')
    with plt.rc_context(PLAIN):
        dp = np.unique(d['d_prime'])
        fig, axs = plt.subplots(1, 3, figsize=(S.TWO, 5.4 * S.CM))
        s = d[d['Phi'] == 0.01]
        axs[0].plot(s['d_prime'], s['pile_stealthy'], '-D', ms=4.5, **S.mark(S.STEALTHY), label=r'stealthy $\chi=0.3$')
        axs[0].plot(s['d_prime'], s['pile_fluid'], '-o', ms=4.5, **S.mark(S.FLUID), label='matched fluid')
        axs[0].set_xlabel("grain diameter $d'$")
        axs[0].set_ylabel('pile fraction')
        axs[0].set_ylim(0, 1)
        axs[0].legend(loc='upper left', handlelength=1.4)
        cols = {0.003: '#7fb1d8', 0.01: '#4292c6', 0.03: '#08519c', 0.1: '#08306b'}
        mk = {0.003: 'v', 0.01: 'o', 0.03: 's', 0.1: '^'}
        off = {0.003: -0.018, 0.01: -0.006, 0.03: 0.006, 0.1: 0.018}   # horizontal shift for legibility only
        for phi in [0.003, 0.01, 0.03, 0.1]:
            s = d[d['Phi'] == phi]
            x = s['d_prime'] + off[phi]
            axs[1].errorbar(x, s['delta_pile'], yerr=[s['delta_pile'] - s['lo_pile'], s['hi_pile'] - s['delta_pile']], fmt='-' + mk[phi],
                            ms=3.5, **S.mark(cols[phi]))
            axs[2].errorbar(x, s['delta_Tinf'], yerr=[s['delta_Tinf'] - s['lo_Tinf'], s['hi_Tinf'] - s['delta_Tinf']], fmt='-' + mk[phi],
                            ms=3.5, **S.mark(cols[phi]), label=f'$\\Phi={phi:g}$')
        for ax in axs[1:]:
            ax.axhline(0, color='0.5', lw=0.6, ls=':')
            ax.set_xlabel("grain diameter $d'$")
        axs[1].set_ylabel(r'pile fraction, stealthy $-$ fluid')
        axs[2].set_ylabel(r'$T_\infty$, stealthy $-$ fluid')
        axs[2].set_ylim(-0.055, 0.175)
        axs[2].set_yticks([-0.05, 0, 0.05, 0.10, 0.15])
        axs[2].legend(loc='upper left', ncol=2, handlelength=1.2, columnspacing=0.8)
        for ax, l in zip(axs, 'abc'):
            ax.set_xticks(dp)
            ax.margins(x=0.06)
            ax.set_title(f'({l})', loc='left')
        save(fig, 'fig_size_window.pdf')


FIGS = {'1': fig1, '2': fig2, '3': fig3, '4': fig4, '5': fig5, '6': fig6, '7': fig7, '8': fig8, 'S1': figs1, 'S2': figs2, 'S3': figs3, 'S4': figs4,
        'S5': figs5, 'S6': figs6, 'S7': figs7, 'S8': figs8, 'S9': figs9}


def main():
    global OUT
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('figures', nargs='*', metavar='FIG', help='1-8, S1-S9 (default: all)')
    ap.add_argument('--out', type=Path, default=None, help='output directory (default: $HG_FIGURES, else <repo>/figures)')
    a = ap.parse_args()
    unknown = [k for k in a.figures if k not in FIGS]
    if unknown:
        ap.error(f'unknown figure(s): {" ".join(unknown)} (choose from {" ".join(FIGS)})')
    if a.out:
        OUT = a.out.resolve()
    plt = S.setup()
    for k in (a.figures or FIGS):
        FIGS[k](plt)


if __name__ == '__main__':
    main()
