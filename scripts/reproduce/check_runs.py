#!/usr/bin/env python3
"""Level B: small runs of the simulator against the expected tables, within their statistical error.

    check_runs.py dilute COLLECT_DIR [--tolerance 4]
    check_runs.py dense RUNS_DIR [--tolerance 4]

dilute  COLLECT_DIR is the output of `launch.py collect` for a sweep of one arrangement per family (the arr000 of data/figure1,
        rho_O = 0.2), a few hundred grains each. For each family and each of trapped_fraction, D_eff, v_y_fit and l_x the value
        of the run is compared with the family mean of data/t1/families.dat (30 arrangements, 2000 grains). The run is one
        arrangement with n grains, so the difference z-score uses
            sigma^2 = se_run^2 + M se_family^2
        with se_run the bootstrap error of the run (galton_stats) and M se_family^2 the variance between arrangements implied by
        the standard error of the family mean over M = 30 arrangements (M = 1 for the lattice, which is one arrangement).
dense   RUNS_DIR holds the dense runs (d' = 1.2, feed rate 0.03, 2500 grains, one arrangement of stealthy and one of fluid). The
        pile share and T_inf (scripts/b1/flow.py) are compared with the class means of data/dense_flow/classes.dat; the
        between-arrangement sd is taken from the half-width of its t interval (sd = hw sqrt(n) / 2) and a run noise of 0.04 is
        added in quadrature.

A single run is chaotic and one arrangement is not the class: this is a screen for gross errors (a wrong contact model, a mis-scaled
arrangement, a broken analysis), not a test of equivalence. Exit status 1 if some |z| exceeds the tolerance.
"""
import argparse
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
sys.path.insert(0, str(ROOT / 'scripts' / 'b1'))
from hgpaths import DATA  # noqa: E402

FAMILY = {'fluid': 'fluid', 'lattice': 'lattice', 'perturbed': 'perturbed-matchv', 'rsa': 'rsa', 'stealthy': 'stealthy-chi0.3'}
OBS = ['trapped_fraction', 'D_eff', 'v_y_fit', 'l_x']
M_ARRANGEMENTS = 30
RUN_NOISE_DENSE = 0.04


def families(path):
    cols = None
    out = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith('# columns:'):
            cols = line.split(':', 1)[1].split()
        elif line and not line.startswith('#') and line.split()[0] == '0.2':
            f = line.split()
            out[f[1]] = f
    return cols, out


def dilute(collect, tol):
    cols, fam = families(DATA / 't1' / 'families.dat')
    bad = 0
    print(f"{'family':10s} {'observable':17s} {'run':>10s} {'se_run':>8s} {'family':>10s} {'se_fam':>8s} {'z':>6s}")
    for arr in sorted(Path(collect).glob('*.arr')):
        cls = arr.name.split('_')[0]
        row = fam[FAMILY[cls]]
        m = 1 if cls == 'lattice' else M_ARRANGEMENTS
        vals = {}
        for line in arr.read_text().splitlines():
            if line.startswith('#'):
                continue
            f = line.split()
            if f[2] in OBS and f[3] == '-':
                vals[f[2]] = (float(f[4]), float(f[5]))
        for name in OBS:
            i = cols.index(name)           # row[i] is the family mean, row[i + 1] its standard error
            ref, se_fam = float(row[i]), float(row[i + 1])
            x, se = vals[name]
            sigma = math.sqrt(se ** 2 + m * se_fam ** 2)
            z = (x - ref) / sigma if sigma > 0 else (0.0 if x == ref else math.inf)
            flag = ''
            if abs(z) > tol:
                bad += 1
                flag = '  <-- outside'
            print(f'{cls:10s} {name:17s} {x:10.4g} {se:8.3g} {ref:10.4g} {se_fam:8.3g} {z:6.2f}{flag}')
    print(f'{bad} of {len(OBS) * len(FAMILY)} comparisons outside {tol:g} sigma')
    return 1 if bad else 0


def dense(runs, tol):
    import flow
    ref = {}
    for line in (DATA / 'dense_flow' / 'classes.dat').read_text().splitlines():
        if not line.startswith('#') and line.strip():
            f = line.split()
            ref[f[0]] = (int(f[1]), f[3:])
    names = ['block', 'tri_share', 'pile_0.01', 'pile_0.03', 'T_inf_0.01', 'T_inf_0.03']

    def cell(cls, name):
        n, cells = ref[cls]
        v, hw = cells[names.index(name)].rstrip(']').split('[')
        return float(v), float(hw) * math.sqrt(n) / 2.0   # mean, between-arrangement sd
    bad = 0
    rows = [r for r in flow.load([str(runs)], True) if abs(r['d'] - 1.2) < 1e-9 and abs(r['rate'] - 0.03) < 1e-9]
    print(f"{'class':10s} {'observable':12s} {'run':>8s} {'class mean':>10s} {'sd':>8s} {'z':>6s}")
    for r in sorted(rows, key=lambda r: r['cls']):
        for key, name in (('pile', 'pile_0.03'), ('T_inf', 'T_inf_0.03')):
            mean, sd = cell(r['cls'], name)
            z = (r[key] - mean) / math.hypot(sd, RUN_NOISE_DENSE)
            flag = ''
            if abs(z) > tol:
                bad += 1
                flag = '  <-- outside'
            print(f"{r['cls']:10s} {name:12s} {r[key]:8.4f} {mean:10.4f} {sd:8.4f} {z:6.2f}{flag}")
    if len(rows) < 2:
        print(f'only {len(rows)} dense runs found under {runs}')
        return 1
    print(f'{bad} comparisons outside {tol:g} sigma')
    return 1 if bad else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0], formatter_class=argparse.RawDescriptionHelpFormatter,
                                 epilog=__doc__.split('\n', 1)[1])
    ap.add_argument('kind', choices=['dilute', 'dense'])
    ap.add_argument('path', type=Path)
    ap.add_argument('--tolerance', type=float, default=4.0, help='largest |z| accepted (default 4)')
    a = ap.parse_args()
    return dilute(a.path, a.tolerance) if a.kind == 'dilute' else dense(a.path, a.tolerance)


if __name__ == '__main__':
    sys.exit(main())
