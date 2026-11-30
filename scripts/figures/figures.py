#!/usr/bin/env python3
"""Figures of the paper (main text and supplement), drawn from the tables under data/ (see scripts/hgpaths.py) in the style of
style.py. Figure 1 also reads one arrangement per family (data/figure1) and the grain paths of its sketch (scripts/figures/make_sketch.sh).

    python3 scripts/figures/figures.py                  # all figures -> figures/fig1_system.pdf ... figS2_fluid_potential.pdf
    python3 scripts/figures/figures.py 2 4              # only figures 2 and 4
    python3 scripts/figures/figures.py S1 S2            # the figures of the Supplemental Material
    python3 scripts/figures/figures.py --out DIR        # write to DIR (default: $HG_FIGURES, else <repo>/figures)

 1 system: arrangements of five families at rho_O = 0.2, S(k) and g(r) of stealthy and fluid, the plane of the two order coordinates
 2 trapped fraction, D_eff and v_y against sigma_m, and the trapped fraction against V traps, both densities
 3 self-averaging: Lx var_b against Lx/a, stealthy and fluid (width series)
 4 capture against trap depth and arrival
 5 size separation (a 50:50 mixture of two sizes) and mixing of two sources
 6 dense flow: pile share against the blocking of the traps, and the ladder from the fluid to the stealthy
 7 summary: the stealthy against its paired fluid in every comparison, and the stealthy with its hyperuniformity removed
 S1 contact model against Bruno et al. (2003): drift velocity, transient, velocity and spreading over the experiment
 S2 fitted pair potential of the matched fluid at both densities

Figure S1 compares with points read from the figures of Bruno et al., Eur. Phys. J. E 11, 131 (2003), which are not distributed with
the repository: put them in $HG_BRUNO_DATA (data/g1_bruno2003/README.md gives the format). Without them the figure shows only our data.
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


def save(fig, name):
    OUT.mkdir(parents=True, exist_ok=True)
    out = OUT / name
    fig.savefig(out)
    print(f'wrote {out}')


# ----------------------------------------------------------------------------- 1 system

def sketch(ax, PatchCollection, Circle):
    """The channel: obstacle band of one stealthy arrangement and the paths of 40 non-interacting grains released together from the
    centre (data/figure1/sketch_paths.dat, written by make_sketch.sh; an illustration, not a measurement)."""
    path = DATA / 'figure1' / 'sketch_paths.dat'
    hdr = {l[2:].split(':')[0]: float(l.split(':')[1]) for l in open(path) if l.startswith('# ') and ':' in l and 'frame' not in l}
    t = np.loadtxt(path)
    yb, yt, x0 = hdr['band_bottom'], hdr['band_top'], hdr['x0']
    h, xy = rd.read_obstacles(DATA / 'figure1' / 'stealthy-chi0.3_rho0.2_arr000.obs')
    W = 18.0
    m = np.abs(xy[:, 0] - x0) < W + 1
    ax.add_collection(PatchCollection([Circle((p[0] - x0, p[1] + yb), float(h['R'])) for p in xy[m]], color=S.STEALTHY, lw=0))
    for g in np.unique(t[:, 1]):
        q = t[t[:, 1] == g]
        q = q[np.argsort(q[:, 0])]
        jump = np.nonzero(np.abs(np.diff(q[:, 2])) > W)[0] + 1
        for seg in np.split(q, jump):
            ax.plot(seg[:, 2], seg[:, 3], color=S.INK, lw=0.3, alpha=0.45)
        last = q[-1]
        if last[3] > yb:                                    # at rest inside the band at the end: trapped
            ax.plot(last[2], last[3], 'o', ms=2.6, mfc='white', mec=S.INK, mew=0.6, zorder=4)
    for y in (yb, yt):
        ax.axhline(y, color='0.5', lw=0.5, ls=':')
    ax.annotate('', xy=(0, yt + 6), xytext=(0, yt + 13), arrowprops=dict(arrowstyle='->', lw=0.7, color=S.INK))
    ax.text(1.2, yt + 10, 'source', fontsize=6.5, va='center')
    ax.plot([], [], 'o', ms=2.6, mfc='white', mec=S.INK, mew=0.6, label='trapped')
    ax.legend(loc='lower left', fontsize=6, handletextpad=0.2, borderaxespad=0.2)
    ax.text(W - 0.5, yb - 4, 'exit', fontsize=6.5, ha='right', va='center')
    ax.annotate('', xy=(-W + 1.5, yt - 14), xytext=(-W + 1.5, yt - 4), arrowprops=dict(arrowstyle='->', lw=0.6, color='0.3'))
    ax.text(-W + 2.8, yt - 9, '$g$', fontsize=7, va='center')
    ax.set_xlim(-W, W)
    ax.set_ylim(0, yt + 14)
    ax.set_aspect('equal')
    ax.set_xticks([-10, 0, 10])
    ax.set_xlabel(r'$x-x_0$ ($d$)')
    ax.set_ylabel(r'$y$ ($d$)')
    ax.tick_params(top=False, right=False)
    S.label(ax, 'a')


def fig1(plt):
    from matplotlib.collections import PatchCollection
    from matplotlib.patches import Circle
    fams = ['lattice', 'perturbed-matchv', 'stealthy-chi0.3', 'fluid', 'rsa']
    names = {'lattice': 'triangular lattice', 'perturbed-matchv': 'perturbed lattice', 'stealthy-chi0.3': r'stealthy, $\chi=0.3$',
             'fluid': 'matched fluid', 'rsa': 'RSA'}
    fig = plt.figure(figsize=(S.TWO, 10.6 * S.CM))
    left, right = fig.subfigures(1, 2, width_ratios=[0.19, 1], wspace=0.02)
    sketch(left.subplots(), PatchCollection, Circle)
    top, bot = right.subfigures(2, 1, height_ratios=[1, 1.45])
    tax = top.subplots(1, 5)
    bax = bot.subplots(1, 3)
    W = 16.0
    for k, f in enumerate(fams):
        ax = tax[k]
        h, xy = rd.read_obstacles(DATA / 'figure1' / f'{f}_rho0.2_arr000.obs')
        R = float(h['R'])
        x0, y0 = 0.5 * float(h['Lx']) - W / 2, 0.5 * float(h['Ly']) - W / 2
        m = (xy[:, 0] > x0 - 1) & (xy[:, 0] < x0 + W + 1) & (xy[:, 1] > y0 - 1) & (xy[:, 1] < y0 + W + 1)
        ax.add_collection(PatchCollection([Circle(p, R) for p in xy[m]], color=S.FAM[f][0], lw=0))
        if k == 0:
            ax.add_patch(Circle((x0 + 2.0, y0 + 2.0), 0.5, fc='none', ec='0.4', lw=0.6))
            ax.text(x0 + 3.0, y0 + 2.0, ' grain', fontsize=6.5, va='center', color='0.3')
        ax.set_xlim(x0, x0 + W)
        ax.set_ylim(y0, y0 + W)
        ax.set_aspect('equal')
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(f'({"bcdef"[k]}) {names[f]}', loc='left', fontsize=7.5)
    D = DATA / 'fluid_control'
    gr, sk = np.loadtxt(D / 'gr.dat'), np.loadtxt(D / 'sk.dat')
    ax = bax[0]
    ks = sk[:, 0] > 0
    ax.loglog(sk[ks, 0], np.maximum(sk[ks, 1], 1e-30), color=S.STEALTHY, label=r'stealthy $\chi=0.3$')
    ax.loglog(sk[ks, 0], sk[ks, 2], color=S.FLUID, ls='--', label='matched fluid')
    ax.set_ylim(1e-3, 3)
    ax.set_xlabel(r'$k$ ($d^{-1}$)')
    ax.set_ylabel(r'$S(k)$')
    ax.legend(loc='lower right')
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
        ax.errorbar(v[0], v[4], xerr=v[1], yerr=v[5], color=col, marker=mk, ls='none', lw=0.6,
                    mfc='white' if f.startswith('perturbed') else col, label=lab)
    ax.set_xlabel(r'$w_1$ (distance to the lattice)')
    ax.set_ylabel(r'$\sigma_m$ (spread of hole radii)')
    ax.set_xlim(left=0)
    ax.set_ylim(bottom=0)
    ax.legend(loc='upper left', bbox_to_anchor=(0.0, 0.9), fontsize=5.5, handletextpad=0.3, labelspacing=0.25)
    S.label(ax, 'i')
    save(fig, 'fig1_system.pdf')
    plt.close(fig)


# ----------------------------------------------------------------------------- 2 T1

def fig2(plt):
    t = rd.read_families(DATA / 't1' / 'families.dat')
    cols = [('sigma_m', 'trapped_fraction', r'$\sigma_m$', r'trapped fraction $f_t$'),
            ('sigma_m', 'D_eff', r'$\sigma_m$', r'$D_{\mathrm{eff}}$'),
            ('sigma_m', 'v_y_fit', r'$\sigma_m$', r'$v_y$'),
            ('v_traps', 'trapped_fraction', r'V traps per obstacle', r'trapped fraction $f_t$')]
    fig, axes = plt.subplots(2, 4, figsize=(S.TWO, 9.6 * S.CM))
    for r, rho in enumerate(('0.2', '0.1')):
        for c, (xk, yk, xl, yl) in enumerate(cols):
            ax = axes[r, c]
            for f, (col, mk, lab) in S.FAM.items():
                x = t[(rho, f)][xk][0]
                y, e = t[(rho, f)][yk]
                ax.errorbar(x, y, yerr=e, color=col, marker=mk, ls='none', lw=0.6,
                            mfc='white' if f.startswith('perturbed') else col, label=lab)
            ax.set_xlabel(xl)
            ax.set_ylabel(yl)
            S.label(ax, 'abcdefgh'[4 * r + c], rf'$\rho_{{\mathrm{{O}}}}={rho}$')
    h, l = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc='outside lower center', ncol=9, fontsize=6, columnspacing=0.8, handletextpad=0.3)
    save(fig, 'fig2_t1.pdf')
    plt.close(fig)


# ----------------------------------------------------------------------------- 3 self-averaging

def fig3(plt):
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
            ax.errorbar(q * dx, L * vb, [L * (vb - lo), L * (hi - vb)], color=col, marker=mk, ls='none', lw=0.7,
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


# ----------------------------------------------------------------------------- 4 T2

def fig4(plt):
    D = DATA / 't2'
    fig, axes = plt.subplots(2, 3, figsize=(S.TWO, 10.4 * S.CM))
    B = np.array([[float(x) for x in r] for r in rd.read_table(D / 'by_barrier.txt')])
    x = 0.5 * (B[:, 0] + np.minimum(B[:, 1], 0.6))
    x[-1] = 0.5
    ticks = ([0, 0.1, 0.2, 0.3, 0.4, 0.5], ['0', '0.1', '0.2', '0.3', '0.4', '>0.4'])
    ax = axes[0, 0]
    for cls, col, (i, j, k) in (('stealthy', S.STEALTHY, (7, 8, 9)), ('fluid', S.FLUID, (10, 11, 12))):
        ax.errorbar(x, B[:, i], yerr=[B[:, i] - B[:, j], B[:, k] - B[:, i]], fmt='o-', color=col, label=cls)
    ax.set_yscale('log')
    ax.set_xlabel(r'trap depth ($d$)')
    ax.set_ylabel('capture per passing grain')
    ax.legend(loc='lower right')
    ax = axes[0, 1]
    ax.axhline(1, color=S.GRID, lw=0.6)
    ax.errorbar(x - 0.006, B[:, 13], yerr=[B[:, 13] - B[:, 14], B[:, 15] - B[:, 13]], fmt='o', mfc='white', color='0.55',
                lw=0.7, label='crude')
    ax.errorbar(x + 0.006, B[:, 16], yerr=[B[:, 16] - B[:, 17], B[:, 18] - B[:, 16]], fmt='o', color=S.INK, lw=0.7,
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
                ax.errorbar(xm, R[:, i], yerr=[R[:, i] - R[:, j], R[:, k] - R[:, i]], fmt='o-', color=col, label=cls)
            ax.set_yscale('log')
            ax.set_xlabel(r'arrival energy $E$ ($mgd$)')
            ax.set_ylabel('captures per visit')
            ax.legend(loc='lower right')
        axr.axhline(1, color=S.GRID, lw=0.6)
        axr.errorbar(xm, R[:, 11], yerr=[R[:, 11] - R[:, 12], R[:, 13] - R[:, 11]], fmt='o', color=S.INK, lw=0.7)
        axr.set_ylabel('fluid / stealthy')
        axr.set_xlabel(r'arrival energy $E$ ($mgd$)' if var == 'E' else r'arrival angle $\varphi$ (deg)')
    for ax, t in zip(axes.flat, 'abcdef'):
        S.label(ax, t)
    save(fig, 'fig4_t2.pdf')
    plt.close(fig)


# ----------------------------------------------------------------------------- 5 S1 and X1

def fig5(plt):
    H = rd.read_exit_hist(DATA / 's1' / 'exit_hist.dat')
    C = 0.5 * (rd.EDGES[:-1] + rd.EDGES[1:])
    fig = plt.figure(figsize=(S.TWO, 10.0 * S.CM))
    gs = fig.add_gridspec(2, 4, height_ratios=[1, 1.1])
    cases = [('eps0.25', 1.2, 1.7, r'DLD, $\varepsilon=0.25$'), ('eps0.4', 1.6, 1.8, r'DLD, $\varepsilon=0.4$'),
             ('stealthy', 0.4, 1.2, 'stealthy'), ('tri', 0.4, 1.8, 'triangular lattice')]
    for k, (cls, a, b, title) in enumerate(cases):
        ax = fig.add_subplot(gs[0, k])
        f1, f2 = rd.density(H[(cls, a)]), rd.density(H[(cls, b)])
        ax.fill_between(C, np.minimum(f1, f2), color='0.82', lw=0, label='overlap')
        ax.plot(C, f1, color=S.INK, lw=0.9, label=f"$d'={a:g}$")
        ax.plot(C, f2, color=S.INK, lw=0.8, ls=(0, (2.5, 1.2)), label=f"$d'={b:g}$")
        ovl = np.minimum(f1, f2).sum() * (rd.EDGES[1] - rd.EDGES[0])
        ax.set_title(f'({"abcd"[k]}) {title}', loc='left', fontsize=7.5)
        ax.text(0.97, 0.62, f'overlap {ovl:.2f}', transform=ax.transAxes, ha='right', fontsize=6.5)
        ax.set_xlabel(r'exit displacement $\Delta x$ ($d$)')
        ax.set_xlim(-60, 40 if cls.startswith('eps') else 60)
        ax.set_ylim(bottom=0)
        ax.legend(loc='upper right', fontsize=6)
        if k == 0:
            ax.set_ylabel('density')
    rows = [l.split() for l in open(DATA / 'x1' / 'mixing.txt') if l.startswith('Iy ')]
    depths = np.arange(5, 75, 5)
    key = {'lattice': 'lattice', 'stealthy': 'stealthy-chi0.3', 'fluid': 'fluid'}
    for k, rho in enumerate(('0.2', '0.1')):
        ax = fig.add_subplot(gs[1, 2 * k:2 * k + 2])
        for r in rows:
            fam, rr, vals = r[1], r[2], np.array([float(v) for v in r[3:]])
            if rr != rho:
                continue
            if fam in key:
                col, mk, lab = S.FAM[key[fam]]
                ax.plot(depths, vals, color=col, marker=mk, ms=2.5, lw=1.1, label=lab if fam != 'stealthy' else r'stealthy $\chi=0.3$',
                        zorder=3)
            else:
                ax.plot(depths, vals, color='0.72', lw=0.6, zorder=1)
        ax.plot([], [], color='0.72', lw=0.6, label='other six families')
        ax.axhline(0.1, color=S.INK, lw=0.5, ls=':')
        ax.set_yscale('log')
        ax.set_xlabel(r'depth $y$ ($d$)')
        ax.set_ylabel(r'segregation intensity $I$')
        ax.set_title(rf'({"ef"[k]}) two sources $2a$ apart, $\rho_{{\mathrm{{O}}}}={rho}$', loc='left', fontsize=7.5)
        if k == 0:
            ax.legend(loc='lower left', fontsize=6)
    save(fig, 'fig5_separation_mixing.pdf')
    plt.close(fig)


# ----------------------------------------------------------------------------- 6 dense flow

def fig6(plt):
    rows = rd.read_dense_rows(DATA / 'dense_flow' / 'arrangements.dat')
    col = {'stealthy': S.STEALTHY, 'fluid': S.FLUID, 'sep': '0.6', 'blo': '#8fb8e8', 'bhi': '#9a5b2a', 'tlo': '#2aa5a0',
           'thi': '#c4483e', 'tnr': '#e8a33a', 'lr20': '#5a4bb5', 'lr5': '#8a7bd5', 'lr2.5': '#b9aee8'}
    lab = {'stealthy': r'stealthy $\chi=0.3$', 'fluid': 'matched fluid', 'sep': 'separated traps', 'blo': 'low-block fluid',
           'bhi': 'high-block fluid', 'tlo': 'low block, few triplets', 'thi': 'low block, many triplets',
           'tnr': 'few triplets, matched narrow pairs', 'lr20': r'stealthy randomised above $20a$',
           'lr5': r'stealthy randomised above $5a$', 'lr2.5': r'stealthy randomised above $2.5a$'}
    fig, axes = plt.subplots(1, 2, figsize=(S.TWO, 8.4 * S.CM), gridspec_kw={'width_ratios': [1.3, 1]})
    ax = axes[0]
    for c in rd.CLASS_ORDER:
        rc = [r for r in rows if r[1] == c and float(r[3]) == 0.01]
        b = rd.mean_ci([float(r[6]) for r in rc])
        t = np.mean([float(r[7]) for r in rc])
        p = rd.mean_ci([float(r[4]) for r in rc])
        ax.errorbar(b[0], p[0], xerr=b[1], yerr=p[1], fmt='o', ms=3 + 50 * t, color=col[c], lw=0.7)
        ax.plot([], [], 'o', ms=4, color=col[c], label=lab[c])
    ax.set_xlabel('block: passages closed by a trapped grain, per trap')
    ax.set_ylabel(r'share of trapped grains in piles, $\Phi=0.01$')
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.2), ncol=3, fontsize=6, columnspacing=0.8, handletextpad=0.2)
    ax.text(0.03, 0.88, 'marker size: triplet share', transform=ax.transAxes, fontsize=6.5, color='0.35')
    S.label(ax, 'a')
    ax = axes[1]
    steps = ('fluid', 'blo', 'tlo', 'tnr', 'stealthy')
    for k, c in enumerate(steps):
        v = [float(r[4]) for r in rows if r[1] == c and float(r[3]) == 0.01]
        m, h = rd.mean_ci(v)
        ax.bar(k, m, color=col[c], width=0.62, lw=0)
        ax.errorbar(k, m, yerr=h, color=S.INK, lw=0.8, capsize=2)
        ax.text(k, m + h + 0.008, f'{m:.3f}', ha='center', fontsize=6.5)
    ax.set_ylim(0, 0.34)
    ax.set_xticks(range(len(steps)), ['matched\nfluid', 'low\nblock', '+ few\ntriplets', '+ matched\nnarrow pairs', 'stealthy'])
    ax.tick_params(axis='x', which='both', top=False)
    ax.set_ylabel(r'share in piles, $\Phi=0.01$')
    S.label(ax, 'b')
    save(fig, 'fig6_dense_flow.pdf')
    plt.close(fig)


# ----------------------------------------------------------------------------- 7 summary

def fig7(plt):
    rows = rd.read_effects(DATA / 'summary' / 'effects.txt')    # written by scripts/tables/make_effects.py
    groups = [('dilute', 'dilute: stealthy / fluid', 'o'), ('dense', 'dense: stealthy / fluid', 's'),
              ('no HU', 'dense: no HU / stealthy', 'D')]
    fig, ax = plt.subplots(figsize=(S.ONE, 7.9 * S.CM))
    y, yt, yl = 0.0, [], []
    for g, title, mk in groups:
        y -= 0.7
        ax.text(-51, y, title, fontsize=6.8, fontstyle='italic', color=S.INK, va='center')
        for r in rows:
            if r['regime'] != g:
                continue
            y -= 1
            ax.errorbar(r['m'], y, xerr=[[r['m'] - r['lo']], [r['hi'] - r['m']]], fmt=mk, color=S.INK, lw=0.8, ms=3)
            yt.append(y)
            yl.append(r['name'])
        y -= 0.3
    ax.axvline(0, color=S.GRID, lw=0.6)
    ax.axvspan(-2, 2, color='0.93', lw=0, zorder=0)
    ax.set_yticks(yt, yl, fontsize=6.3)
    ax.tick_params(axis='y', which='both', right=False, left=False)
    ax.set_ylim(y - 0.2, 0.1)
    ax.set_xlim(-52, 11)
    ax.set_xlabel('relative effect (%)')
    save(fig, 'fig7_summary.pdf')
    plt.close(fig)


# ----------------------------------------------------------------------------- S1 contact model against Bruno et al. (2003)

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
            ax.plot(pts[:, 1], pts[:, 2], mk, color=S.INK, mfc='white' if k == 'sim' else S.INK, ms=4 if k == 'exp' else 3.2,
                    mew=0.7, ls='none', label=lab)
    prod = np.array(tab['e0.5_mu0.3'])
    sweep = [np.array(tab[k]) for k in tab if k not in ('e0.1_mu0.3', 'e0.95_mu0.19')]
    lo, hi = np.min([s[:, 2] for s in sweep], axis=0), np.max([s[:, 2] for s in sweep], axis=0)
    for L, mk in ((5.4, 'D'), (2.7, 's')):
        m = prod[:, 0] == L
        ax.vlines(prod[m, 1], lo[m], hi[m], color=S.STEALTHY, lw=0.7, alpha=0.6)
        ax.plot(prod[m, 1], prod[m, 2], mk, color=S.STEALTHY, ms=3.2, ls='none',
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
        cx.errorbar(vy / vexp, ry, [[ry - rlo], [rhi - ry]], fmt='o', color=col, mfc='white' if ev else col, ms=3, lw=0.7)
        off = {'e0.5_mu0.3': (-30, 3), 'e0.35_mu0': (4, 4), 'ev_en0.35_et0.7': (-52, -9)}
        if key in off:
            lab = {'e0.5_mu0.3': 'production', 'e0.35_mu0': r'$\mu=0$', 'ev_en0.35_et0.7': 'Ref. coefficients'}[key]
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


# ----------------------------------------------------------------------------- S2 the potential of the matched fluid

def figs2(plt):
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


FIGS = {'1': fig1, '2': fig2, '3': fig3, '4': fig4, '5': fig5, '6': fig6, '7': fig7, 'S1': figs1, 'S2': figs2}


def main():
    global OUT
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('figures', nargs='*', metavar='FIG', help='1-7, S1, S2 (default: all)')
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
