#!/usr/bin/env python3
"""Triangular lattice (descriptive): (E1) the observation window and (E2) bounds on the effect of
the free strip above the lattice and of the source phase. No new simulation: reads the 300 runs of EX and the 60 of EX_TRI.

    ex_tri_window.py [--outdir data/ex]

A. Window. Each EX run lasts until the 2000 grains are fed and at rest (duration ~ 1/rate), and a grain still inside at the end is
   'trapped' and has no t_exit, so the tail of t_exit and the transmission of EX depend on the window. Common window, as scripts/ex/ex_audit.py: the low and middle rates are censored with the window of the high rate,
   W(id) = T_high - id/(rate_high Lx), T_high = mean t_end of the 100 high-rate runs; a grain counts as exited only if it exited and
   t_exit <= W(id). The lattice runs end with the board empty (stop: empty, nothing censored); for comparison it is also censored
   with the same W(id). Reported, per rate and class: sd of ln t, q99, share of the injected grains with t_exit > 150 (above the
   maximum t of the lattice, ~145), per arrangement (min-max) and pooled; KS D of t (lattice against the class at the common window)
   and D_arr (each arrangement against the rest of its class, common window).
B. Source phase. The source window u in [-2, 2] (4 d) is wider than the lattice period a = 2.4028, and the lattice is invariant under
   x -> x + a, so every phase of the injection point relative to the lattice is sampled. dx (displacement from the grain's own
   injection point) is binned by the phase phi = (u mod a)/a (6 bins): sd of dx and median t per bin, with the seed spread.
C. Free strip. The lattice rows end 2.08 d below the top of the band (Ly - y_top): free fall at speed <= sqrt(2 * 10.68) (the
   drop from the injection point, y = 96.7729, to the top of the band, y = 86.0926).
"""
import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hgpaths import DATA  # noqa: E402
import ex_audit as A  # noqa: E402
import ex_common as C  # noqa: E402
import ex_load as L  # noqa: E402
import ex_tri as X  # noqa: E402
import ex_tri_load as TL  # noqa: E402

THRESH = 150.0
A_LAT = 2.40281141413
N_PHASE = 6
Y_INJ, Y_BAND_TOP, STRIP = 96.7729, 86.0926, 74.9122461 - 72.8313504


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--outdir', default=str(DATA / 'ex'))
    args = ap.parse_args()
    out = Path(args.outdir)
    D = L.load_ex()
    T = TL.load_tri()
    prov = L.provenance([__file__, X.__file__, TL.__file__, A.__file__, C.__file__, L.__file__]) + L.input_provenance(D) + TL.input_provenance(T)
    R_HIGH = L.RATES[2]
    T_high = np.mean([r['t_end'] for r in D['runs'] if r['rate'] == R_HIGH])

    def window_ok(r):
        if r['rate'] == R_HIGH:
            return ~r['trapped']
        W = T_high - r['id'] / (R_HIGH * L.LX)
        return (~r['trapped']) & (r['t_exit'] <= W)
    G_own = A.group(D, None)
    G_com = A.group(D, None, exit_ok=window_ok)

    def arr_tail(g):
        ln = [np.log(t) for t in g['t']]
        return dict(sd=np.array([x.std(ddof=1) for x in ln]), q99=np.array([np.quantile(t, 0.99) for t in g['t']]),
                    f150=np.array([(t > THRESH).sum() for t in g['t']]) / g['n_total'], f150e=np.array([(t > THRESH).mean() for t in g['t']]),
                    transm=g['n_exit'] / g['n_total'])
    rows, txt = [], [f'# EX_TRI window (common window of the high rate): T_high = {T_high:.1f}; threshold for the tail share t_exit > {THRESH:g}']
    lat_stats, lat_t = {}, {}
    for rate in C.RATES:
        rr = sorted([r for r in T['runs'] if r['rate'] == rate], key=lambda r: r['k'])
        t_own, t_com, n_inj = [], [], 0
        for r in rr:
            ok = ~r['trapped']
            W = T_high - r['id'] / (R_HIGH * L.LX)
            t_own.append(r['t_exit'][ok])
            t_com.append(r['t_exit'][ok & (r['t_exit'] <= W)])
            n_inj += len(r['id'])
        to, tc = np.concatenate(t_own), np.concatenate(t_com)
        lat_t[rate] = (to, tc, t_own, t_com)
        lat_stats[rate] = dict(tmax=to.max(), n_gt145=int((to > 145.0).sum()), n_gt150=int((to > THRESH).sum()), n=len(to), n_lost_com=len(to) - len(tc),
                               sd_own=np.log(to).std(ddof=1), sd_com=np.log(tc).std(ddof=1), q99_own=np.quantile(to, 0.99), q99_com=np.quantile(tc, 0.99),
                               tmax_run_end=min(r['t_end'] for r in rr))
        s = lat_stats[rate]
        txt.append(f'lattice {rate:.9f}: t_max {s["tmax"]:.1f} (shortest run lasts {s["tmax_run_end"]:.0f}); grains with t > 145: {s["n_gt145"]}, t > {THRESH:g}: {s["n_gt150"]} of {s["n"]}; '
                   f'sd ln t {s["sd_own"]:.4f}; q99 {s["q99_own"]:.2f}; censored with the common window: lost {s["n_lost_com"]} grains, sd ln t {s["sd_com"]:.4f}, q99 {s["q99_com"]:.2f}')
    cls_stats = {}
    for rate in C.RATES:
        for cls in C.CLASSES:
            st = {}
            for tag, G in (('own', G_own), ('com', G_com)):
                g = G[(cls, rate)]
                a = arr_tail(g)
                pooled = np.concatenate(g['t'])
                a['q99_pool'] = np.quantile(pooled, 0.99)
                a['sd_pool'] = np.log(pooled).std(ddof=1)
                a['pooled'] = pooled
                a['arr_t'] = g['t']
                st[tag] = a
            cls_stats[(cls, rate)] = st
            for tag in ('own', 'com'):
                a = st[tag]
                txt.append(f'{cls:8s} {rate:.9f} {tag}: sd ln t per arrangement [{a["sd"].min():.3f}, {a["sd"].max():.3f}] (pooled {a["sd_pool"]:.3f}); q99 per arrangement [{a["q99"].min():.0f}, {a["q99"].max():.0f}] '
                           f'(pooled {a["q99_pool"]:.0f}); share of the injected grains with t > {THRESH:g} per arrangement [{100 * a["f150"].min():.2f}, {100 * a["f150"].max():.2f}] %; '
                           f'transmission [{a["transm"].min():.4f}, {a["transm"].max():.4f}]')
    # KS of t: lattice (own, and censored) against the class at the common window; D_arr at the common window
    ks_rows = []
    for rate in C.RATES:
        to, tc, _, _ = lat_t[rate]
        for cls in C.CLASSES:
            a = cls_stats[(cls, rate)]['com']
            xc = np.log10(a['pooled'])
            d_own = X.ks_exact(np.log10(to), xc)
            d_cen = X.ks_exact(np.log10(tc), xc)
            arrs = [np.log10(t) for t in a['arr_t']]
            Da = [X.ks_exact(arrs[i], np.concatenate([arrs[j] for j in range(C.NARR) if j != i])) for i in range(C.NARR)]
            ks_rows.append((rate, cls, d_own, d_cen, min(Da), float(np.median(Da)), max(Da)))
            txt.append(f'KS t, common window, {cls:8s} {rate:.9f}: D(lattice own) {d_own:.4f}, D(lattice censored) {d_cen:.4f}, D_arr min/med/max {min(Da):.4f}/{np.median(Da):.4f}/{max(Da):.4f}')
    # ------------------------------------------------------------------- B. source phase
    txt.append(f'## B. source phase: phi = (u mod a)/a, u = x_inject - injection_x, a = {A_LAT}; {N_PHASE} bins; dx from the grain\'s own injection point; mean over seeds +- sd/sqrt(20)')
    ph_rows = []
    edges = np.linspace(0, 1, N_PHASE + 1)
    for rate in C.RATES:
        rr = sorted([r for r in T['runs'] if r['rate'] == rate], key=lambda r: r['k'])
        per_sd = np.full((len(rr), N_PHASE), np.nan)
        per_t = np.full((len(rr), N_PHASE), np.nan)
        per_n = np.zeros((len(rr), N_PHASE), int)
        pool_t = [[] for _ in range(N_PHASE)]
        for i, r in enumerate(rr):
            phi = (((r['x_inject'] - L.INJ_X) % A_LAT) / A_LAT)
            b = np.minimum((phi * N_PHASE).astype(int), N_PHASE - 1)
            ok = ~r['trapped']
            for k in range(N_PHASE):
                m = ok & (b == k)
                per_n[i, k] = m.sum()
                per_sd[i, k] = r['dx'][m].std(ddof=1)
                per_t[i, k] = np.median(r['t_exit'][m])
                pool_t[k].append(r['t_exit'][m])
        msd, ssd = per_sd.mean(axis=0), per_sd.std(axis=0, ddof=1) / np.sqrt(len(rr))
        mt, st_ = per_t.mean(axis=0), per_t.std(axis=0, ddof=1) / np.sqrt(len(rr))
        # spread among phase bins against the seed noise: max-min of the bin means; paired per seed (bin sd - mean over bins of that seed)
        dev = per_sd - per_sd.mean(axis=1, keepdims=True)
        chi = float(((dev.mean(axis=0) / (dev.std(axis=0, ddof=1) / np.sqrt(len(rr)))) ** 2).sum())
        tmax_b = np.array([np.concatenate(x).max() for x in pool_t])
        sdl_b = np.array([np.log(np.concatenate(x)).std(ddof=1) for x in pool_t])
        ph_rows.append((rate, msd, ssd, mt, st_, per_n.sum(axis=0), chi, tmax_b, sdl_b))
        txt.append(f'{rate:.9f}: grains per bin {per_n.sum(axis=0).tolist()}; sd of dx per bin ' + ' '.join(f'{v:.2f}({e:.2f})' for v, e in zip(msd, ssd))
                   + f'; max-min {msd.max() - msd.min():.2f} d; median t per bin ' + ' '.join(f'{v:.2f}({e:.2f})' for v, e in zip(mt, st_))
                   + f'; max-min {mt.max() - mt.min():.2f}; t_max per bin ' + ' '.join(f'{v:.0f}' for v in tmax_b) + '; sd ln t per bin ' + ' '.join(f'{v:.3f}' for v in sdl_b)
                   + f'; sum of squared paired z of the sd over bins {chi:.1f} (6 bins, 5 dof)')
    # ------------------------------------------------------------------- C. strip
    v_top = np.sqrt(2 * (Y_INJ - Y_BAND_TOP))
    txt.append(f'## C. free strip: Ly - y_top(lattice) = {STRIP:.4f} d; drop injection -> band top = {Y_INJ - Y_BAND_TOP:.4f} d, speed at the band top sqrt(2 g h) = {v_top:.3f}; extra time <= strip / v_top = {STRIP / v_top:.3f}')
    txt.append(f'excess width of dx in quadrature, sqrt(sigma_lat^2 - sigma_class^2): ' + ', '.join(
        f'{rate:g}: {np.sqrt(X.pooled_stats([dict(dx=r["dx_inj"][~r["trapped"]], t=r["t_exit"][~r["trapped"]], n_exit=int((~r["trapped"]).sum())) for r in sorted([q for q in T["runs"] if q["rate"] == rate], key=lambda q: q["k"])])["sd_dx"] ** 2 - X.class_pooled_stats(A.group(D, None)[("stealthy", rate)])["sd_dx"] ** 2):.2f}' for rate in C.RATES))
    # ------------------------------------------------------------------- files
    with open(out / 'ex_tri_window.tsv', 'w') as f:
        f.write('# EX_TRI, observation window, source phase and free strip (descriptive; scripts/ex/ex_tri_window.py)\n')
        f.write('\n'.join(prov) + '\n')
        f.write(f'# common window of the high rate: T_high = {T_high:.1f}; tail threshold t_exit > {THRESH:g}\n')
        f.write('# part A: group window feed_rate | sd_ln_t (arr min, arr max, pooled) | q99 (arr min, arr max, pooled) | share of injected grains with t > threshold, % (arr min, arr max) | transmission (arr min, arr max)\n')
        for rate in C.RATES:
            for cls in C.CLASSES:
                for tag in ('own', 'com'):
                    a = cls_stats[(cls, rate)][tag]
                    f.write(f'A {cls} {tag} {rate:g} {a["sd"].min():.4f} {a["sd"].max():.4f} {a["sd_pool"]:.4f} {a["q99"].min():.1f} {a["q99"].max():.1f} {a["q99_pool"]:.1f} '
                            f'{100 * a["f150"].min():.3f} {100 * a["f150"].max():.3f} {a["transm"].min():.4f} {a["transm"].max():.4f}\n')
            s = lat_stats[rate]
            f.write(f'A triangular own {rate:g} {s["sd_own"]:.4f} {s["sd_own"]:.4f} {s["sd_own"]:.4f} {s["q99_own"]:.1f} {s["q99_own"]:.1f} {s["q99_own"]:.1f} {100 * s["n_gt150"] / (20 * L.N_GRAINS):.3f} {100 * s["n_gt150"] / (20 * L.N_GRAINS):.3f} 1.0000 1.0000\n')
            f.write(f'A triangular com {rate:g} {s["sd_com"]:.4f} {s["sd_com"]:.4f} {s["sd_com"]:.4f} {s["q99_com"]:.1f} {s["q99_com"]:.1f} {s["q99_com"]:.1f} nan nan {1 - s["n_lost_com"] / (20 * L.N_GRAINS):.4f} {1 - s["n_lost_com"] / (20 * L.N_GRAINS):.4f}\n')
        f.write('# part K: KS of log10 t at the common window: rate class D(lattice own) D(lattice censored) D_arr_min D_arr_med D_arr_max\n')
        for r in ks_rows:
            f.write(f'K {r[0]:g} {r[1]} ' + ' '.join(f'{v:.4f}' for v in r[2:]) + '\n')
        f.write(f'# part B: source phase, {N_PHASE} bins of phi = (u mod a)/a: rate bin n_grains sd_dx se_sd median_t se_median_t t_max sd_ln_t (the last two pool the 20 seeds)\n')
        for rate, msd, ssd, mt, st_, nn, chi, tmax_b, sdl_b in ph_rows:
            for k in range(N_PHASE):
                f.write(f'B {rate:g} {k} {nn[k]} {msd[k]:.3f} {ssd[k]:.3f} {mt[k]:.3f} {st_[k]:.3f} {tmax_b[k]:.1f} {sdl_b[k]:.4f}\n')
    (out / 'ex_tri_window.txt').write_text('\n'.join(prov + txt) + '\n')
    print('\n'.join(txt))


if __name__ == '__main__':
    main()
