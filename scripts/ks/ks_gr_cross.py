#!/usr/bin/env python3
"""Follow-up of ks_gr.py (descriptive): does the g(r) of each class change between the
fluid_control box (fc) and the production boxes of T1 (rho_O = 0.2)?

    ks_gr_cross.py [--arrays runs/arrays] [--outdir data/ks]

ks_gr.py finds that the matched fluid and the stealthy pattern differ in g(r) for r < 3a in T1 but not in fc. Three
explanations were possible: (a) the fluid potential, fitted in the fc box, does not transfer to the T1 box (the fluid of T1 would differ from the fluid of fc);
(b) the reference stealthy patterns of the fit (the 8 of fc) differ from the 30 stealthy of T1 (the stealthy of T1 would differ from the stealthy of fc);
(c) both. This script compares, WITHIN each class, the patterns of fc with those of T1 at rho_O = 0.2 (same a, same bins):
the same statistic as ks_gr.py (T_chi = sum of Welch t^2 over r < 3a, and over 3a < r <= 5a; T_max), p by permutation of the
set label between patterns (20000, seed 20261209), and the relative difference of the mean g (T1 over fc) in the windows
0.8-1.2 a and 1.3-1.7 a with a bootstrap over patterns (4000). Same unit (the pattern), same caveats as ks_gr.py; with 8 reference
patterns it has low power for small differences, and it is a single descriptive comparison. The causes of a difference (box
size, seed, convergence of the generator or of the fit) are NOT tested here.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hgpaths import DATA, RUNS  # noqa: E402
import arrdata as ad  # noqa: E402
import ks_gr as kg  # noqa: E402
import permvec as pv  # noqa: E402

NPERM = 20000
SEED = 20261209


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--arrays', default=str(RUNS / 'arrays'))
    ap.add_argument('--outdir', default=str(DATA / 'ks'))
    args = ap.parse_args()
    S = ad.sets(args.arrays)
    files = [p for k in ('fc', 't1_0.2') for cl in S[k] for pair in cl for p in (pair[0],)]
    out = ['# ks_gr_cross.py: descriptive. g(r) of each class compared between the fc patterns and the T1 patterns (rho_O = 0.2), same statistic as ks_gr.py',
           f'# permutations {NPERM} (seed {SEED}); label = T1 (True) against fc']
    out += pv.provenance([__file__, kg.__file__, pv.__file__, ad.__file__],
                         [f'inputs: sha256 of the list of the {len(files)} .stats files {pv.sha_of_files(files)}'])
    out.append('# the causes of a difference (box size, seed, convergence) are not tested')
    rng = np.random.default_rng(SEED)
    for ci, cname in ((0, 'stealthy'), (1, 'fluid')):
        Gf, _, r, a, _ = kg.load_g(S['fc'][ci])
        Gt, _, _, _, _ = kg.load_g(S['t1_0.2'][ci])
        X = np.vstack([Gf, Gt])
        n, nB = len(X), len(Gt)
        lab = np.zeros((1, n), bool)
        lab[0, len(Gf):] = True
        ne = X.var(0) > 0
        rngs = {'fit r<3a': np.nonzero(ne & (r < 3 * a))[0], 'beyond 3a<r<=5a': np.nonzero(ne & (r > 3 * a))[0]}
        t = pv.t_matrix(X, lab)
        Tn = pv.t_matrix(X, pv.label_perms(n, nB, NPERM, rng))
        out.append(f'## {cname}: fc ({len(Gf)} patterns) against T1 ({len(Gt)} patterns)')
        for k, c in rngs.items():
            chi_o, mx_o = (float(v[0]) for v in pv.chi_and_max(t, c))
            nc, nm = pv.chi_and_max(Tn, c)
            out.append(f'{k} | {len(c)} bins | T_chi {chi_o:.1f} (null mean {nc.mean():.1f}, 95th pct {np.quantile(nc, 0.95):.1f}) p = {pv.fmt_p(pv.p_random(chi_o, nc), NPERM)} | '
                       f'T_max {mx_o:.2f} (null 95th pct {np.quantile(nm, 0.95):.2f}) p = {pv.fmt_p(pv.p_random(mx_o, nm), NPERM)}')
        for lo, hi in ((0.8, 1.2), (1.3, 1.7)):
            est, ci_, nb = kg.window_ratio(Gf, Gt, r, lo * a, hi * a, rng)    # ratio of the second argument to the first: T1 over fc
            out.append(f'window {lo}a-{hi}a ({nb} bins): T1 over fc {100 * est:+.2f} % [{100 * ci_[0]:+.2f}, {100 * ci_[1]:+.2f}]')
    text = '\n'.join(out) + '\n'
    (Path(args.outdir) / 'ks_gr_cross.txt').write_text(text)
    print(text)


if __name__ == '__main__':
    main()
