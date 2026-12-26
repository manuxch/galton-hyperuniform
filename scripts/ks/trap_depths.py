#!/usr/bin/env python3
"""Per-trap depths of the Lx series (descriptive).

    trap_depths.py --arrays runs/arrays/lx_series --sites SITES_DIR \
                   --p2d external/build/persistence2D/persistence2D --output FILE.tsv.gz

The depth of a V trap is the persistence of its H0 bar in the exact height filtration of the accessible
region (persistence2D, `filtration: height_exact`), as in scripts/t2/barrier_capture.py (T2, part 1).
The bars are computed with `barrier_capture.barriers` and joined by position to the V sites of
`trap_capture.read_sites`, with the same filter (flux > 0) and the same join (match within 1e-3 d) as
`barrier_capture.py --half all`, whose main() holds the join inline (copied here, not changed).

Output: one row per trap: arr (first 16 hex digits of sha256_body), class, Lx, depth, captures, flux, N.
Printed at the end: trap counts and mean depth per class (62159 stealthy, 63467 fluid; means 0.139 and 0.141).
"""
import argparse
import gzip
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 't2'))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'lx_series'))
import barrier_capture as bc  # noqa: E402
import trap_capture as tc  # noqa: E402
sys.path.insert(0, str(Path(__file__).resolve().parent))
import permks  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--arrays', required=True)
    ap.add_argument('--sites', required=True)
    ap.add_argument('--p2d', required=True)
    ap.add_argument('--rho-o', default='0.2')
    ap.add_argument('--classes', default='stealthy,fluid')
    ap.add_argument('--output', required=True)
    args = ap.parse_args()
    A, B = args.classes.split(',')
    obs = sorted(Path(args.arrays).glob(f'*/rho{args.rho_o}/*/*.obs'))
    obs = [f for f in obs if f.parent.name in (A, B)]
    bar = bc.barriers(args.p2d, obs)
    d = tc.read_sites(args.sites)
    keep = np.isin(d['class'], [A, B]) & (d['flux'] > 0)
    d = {k: v[keep] for k, v in d.items()}
    b = np.full(len(d['x']), np.nan)
    for a in np.unique(d['arr']):
        m = np.nonzero(d['arr'] == a)[0]
        B_ = bar[a]
        Lx = d['Lx'][m[0]]
        for i in m:
            dx = np.abs(B_[:, 0] - d['x'][i])
            dx = np.minimum(dx, Lx - dx)
            dd = np.hypot(dx, B_[:, 1] - d['y'][i])
            k = dd.argmin()
            if dd[k] < 1e-3:
                b[i] = B_[k, 2]
    ok = np.isfinite(b)
    with gzip.open(args.output, 'wt') as f:
        f.write(f'# trap_depths.py: depth = persistence of the H0 bar (height_exact), V traps with flux > 0, rho_O={args.rho_o}\n')
        f.write(f'# arrays {args.arrays}; sites {args.sites}; {int(ok.sum())} traps ({int((~ok).sum())} without a matching bar)\n')
        f.write('\n'.join(permks.provenance([__file__, bc.__file__, tc.__file__], args.p2d)) + '\n')
        f.write('# columns: arr class Lx depth captures flux N\n')
        for i in np.nonzero(ok)[0]:
            f.write(f"{d['arr'][i]} {d['class'][i]} {d['Lx'][i]:.6f} {b[i]:.8g} {int(d['captures'][i])} "
                    f"{d['flux'][i]:.8g} {int(d['N'][i])}\n")
    for c in (A, B):
        m = ok & (d['class'] == c)
        print(f'{c}: arrangements {len(np.unique(d["arr"][m]))}, traps {int(m.sum())}, mean depth {b[m].mean():.5f}')


if __name__ == '__main__':
    main()
