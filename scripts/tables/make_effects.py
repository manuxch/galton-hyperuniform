#!/usr/bin/env python3
"""Summary table of the paper (Fig. 7): the stealthy arrangement against its paired fluid in every comparison, and the stealthy
with its hyperuniformity removed against the stealthy, as relative effects with 95 % intervals.

    python3 scripts/tables/make_effects.py [--data DIR] [--output FILE]

Every row is computed from the result table of its own stage under DATA (see scripts/hgpaths.py); nothing is typed in. With
S the stealthy class and F the fluid class:

  compare_classes table (lx_series)   effect = S/F - 1 = -diff/mean_F, interval from the bootstrap interval of diff = F - S
  class ratio fluid/stealthy r        effect = 1/r - 1, the interval from 1/r_hi - 1 and 1/r_lo - 1
  ratio stealthy/fluid r              effect = r - 1
  difference S - F of a mean M        effect = difference / M_F, interval likewise (the denominator carries no uncertainty)
  pile share (class means)            effect = S/F - 1; the interval is built from the two t half-widths of the class means in
                                      quadrature, (S - F -+ sqrt(hS^2 + hF^2)) / F, without the uncertainty of the denominator
  hyperuniformity removed (T4)        effect = (lr - S)/S, the paired difference over the mean of the stealthy

Output: data/summary/effects.txt, columns separated by '|':
regime | observable | effect | lo | hi | n | source, with effects in percent. The regime is dilute, dense or no HU.
"""
import argparse
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import hgpaths

NUM = r'[+-]?\d+(?:\.\d+)?'
IV = rf'({NUM}) \[({NUM}), ({NUM})\]'


def floats(m):
    return [float(x) for x in m.groups()]


def search(path, pattern, what):
    m = re.search(pattern, Path(path).read_text(), re.M)
    if not m:
        raise SystemExit(f'{path}: {what} not found')
    return m


def compare_row(path, observable, where):
    """Row of a compare_classes table: (effect, lo, hi) of stealthy over fluid, in percent, and the arrangements per class."""
    text = Path(path).read_text()
    n = re.search(r'# A: stealthy = .*\((\d+) arrangements\)', text).group(1)
    for line in text.splitlines():
        f = line.split()
        if not line.startswith('#') and f[0] == observable and f[1] == where:
            mean_f, diff, dlo, dhi = float(f[5]), float(f[6]), float(f[7]), float(f[8])
            return (-100 * diff / mean_f, -100 * dhi / mean_f, -100 * dlo / mean_f), n
    raise SystemExit(f'{path}: {observable} at {where} not found')


def ratio_row(path, key):
    """Ratio fluid/stealthy with its interval, from a line that starts with `key` (columns: key ratio lo hi ...) or contains it."""
    for line in open(path):
        if key in line:
            m = re.search(rf'{re.escape(key)}\s+(\d+\.\d+)\s+(?:\[)?(\d+\.\d+)[ ,]+(\d+\.\d+)', line)
            if m:
                return floats(m)
    raise SystemExit(f'{path}: {key} not found')


def inverse(r, lo, hi):
    """Effect of stealthy over fluid, in percent, from the ratio fluid/stealthy and its interval."""
    return 100 * (1 / r - 1), 100 * (1 / hi - 1), 100 * (1 / lo - 1)


def build(data):
    rows = []

    def add(regime, name, eff, n, source):
        rows.append((regime, name, eff, n, source))

    lx = data / 'lx_series'
    eff, n = compare_row(lx / 'compare_Lx358.019.txt', 'trapped_fraction', '-')
    add('dilute', 'trapped fraction', eff, n,
        'lx_series/compare_Lx358.019.txt, trapped_fraction, Lx = 358')

    r, lo, hi = ratio_row(lx / 'trap_capture.txt', 'width+shape+surroundings')
    add('dilute', 'capture per trap, equal shape', inverse(r, lo, hi), '800 (both classes)',
        'lx_series/trap_capture.txt, model width+shape+surroundings: ratio fluid/stealthy')

    t2 = data / 't2'
    r, lo, hi = ratio_row(t2 / 'barrier_capture_confirm.txt', 'width+shape+surroundings+neighbours+barrier')
    n = search(t2 / 'barrier_capture_confirm.txt', r'arrangements (\d+)', 'arrangement count').group(1)
    add('dilute', 'capture per trap, equal depth', inverse(r, lo, hi), f'{n} (both classes)',
        't2/barrier_capture_confirm.txt, model width+shape+surroundings+neighbours+barrier: ratio fluid/stealthy')

    r, lo, hi = ratio_row(t2 / 'arrival_confirm.txt', 'T2c class ratio M1 (+ arrival bins)')
    n = search(t2 / 'arrival_confirm.txt', r'arrangements (\d+)', 'arrangement count').group(1)
    add('dilute', 'capture per visit, equal arrival', inverse(r, lo, hi), f'{n} (both classes)',
        't2/arrival_confirm.txt, T2c class ratio M1: ratio fluid/stealthy')

    eff, n = compare_row(lx / 'compare_Lx358.019.txt', 'D_eff', '-')
    add('dilute', r'$D_{\mathrm{eff}}$', eff, n, 'lx_series/compare_Lx358.019.txt, D_eff, Lx = 358')

    s1 = data / 's1' / 'sieve_confirm.txt'
    m = search(s1, rf"^S1c .*\n(?:.*\n)*?    d'=1 +({NUM}) \[({NUM}), ({NUM})\]", "S1c ratio at d' = 1")
    r, lo, hi = floats(m)
    ns = search(s1, r'^    stealthy +1 +T=.* runs=(\d+)$', 'stealthy runs at d = 1').group(1)
    nf = search(s1, r'^    fluid +1 +T=.* runs=(\d+)$', 'fluid runs at d = 1').group(1)
    add('dilute', r"spread of $\Delta x$, $d'=1$", (100 * (r - 1), 100 * (lo - 1), 100 * (hi - 1)), f'{ns}/{nf} runs',
        "s1/sieve_confirm.txt, S1c, sd ratio stealthy/fluid at d' = 1")

    x1 = data / 'x1' / 'mixing.txt'
    m = search(x1, rf'^X1a rho 0\.2 equal: I35 stealthy - fluid ({NUM}) \[({NUM}), ({NUM})\]', 'X1a at rho 0.2')
    d, dlo, dhi = floats(m)
    m = search(x1, rf'^fluid rho 0\.2 n (\d+) .*\| I35 ({NUM}) ', 'I35 of the fluid at rho 0.2')
    n, i35 = m.group(1), float(m.group(2))
    add('dilute', r'two-source segregation $I_{35}$', (100 * d / i35, 100 * dlo / i35, 100 * dhi / i35), n,
        'x1/mixing.txt, X1a at rho 0.2 over the mean I35 of the fluid')

    b1c = data / 'b1c' / 'confirm.txt'
    m = search(b1c, rf'^C1 .*: ({NUM}) \[({NUM}), ({NUM})\]', 'C1')
    d, dlo, dhi = floats(m)
    tf = float(search(b1c, rf'^0\.03 .*\| fluid ({NUM}) ({NUM}) ', 'fluid T_inf at Phi = 0.03').group(2))
    n = search(b1c, r'stealthy (\d+), fluid (\d+)', 'arrangements').group(1)
    add('dense', r'$T_\infty$, $\Phi=0.03$', (100 * d / tf, 100 * dlo / tf, 100 * dhi / tf), n,
        'b1c/confirm.txt, C1 over the mean T_inf of the fluid at Phi = 0.03')

    cls = {}
    for line in open(data / 'dense_flow' / 'classes.dat'):
        if not line.startswith('#'):
            f = line.split()
            cls[f[0]] = (f[1], f[3:])
    cell = re.compile(r'([\d.]+)\[([\d.]+)\]')
    # classes.dat columns after the stage list: block tri_share pile_0.01 pile_0.03 T_inf_0.01 T_inf_0.03
    (ns, vs), (nf, vf) = cls['stealthy'], cls['fluid']
    ps = [float(x) for x in cell.match(vs[2]).groups()]
    pf = [float(x) for x in cell.match(vf[2]).groups()]
    h = math.hypot(ps[1], pf[1])
    add('dense', r'pile share, $\Phi=0.01$',
        (100 * (ps[0] / pf[0] - 1), 100 * (ps[0] - pf[0] - h) / pf[0], 100 * (ps[0] - pf[0] + h) / pf[0]), f'{ns}/{nf}',
        'dense_flow/classes.dat, pile share at feed rate 0.01, intervals in quadrature (*)')

    t4 = data / 't4' / 'confirm.txt'
    ts = float(search(t4, rf'^Phi 0\.03: .*\n +means: stealthy ({NUM}) ({NUM}) ', 'stealthy T_inf at Phi = 0.03').group(2))
    n = search(t4, r'stealthy (\d+), fluid', 'arrangements').group(1)
    for key, cut, label in (('T4a', 20, 'T4a'), ('T4b', 5, 'T4b')):
        m = search(t4, rf'^{key} .*: ({NUM}) \[({NUM}), ({NUM})\]$', key)
        d, dlo, dhi = floats(m)
        add('no HU', rf'$T_\infty$, HU removed above ${cut}a$', (100 * d / ts, 100 * dlo / ts, 100 * dhi / ts), n,
            f't4/confirm.txt, {label} over the mean T_inf of the stealthy at Phi = 0.03')
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--data', type=Path, default=hgpaths.DATA, help='directory of the result tables (default: $HG_DATA)')
    ap.add_argument('--output', type=Path, default=None, help='default: <data>/summary/effects.txt')
    a = ap.parse_args()
    rows = build(a.data)
    out = a.output or a.data / 'summary' / 'effects.txt'
    out.parent.mkdir(parents=True, exist_ok=True)
    lines = ['# Relative effect of the stealthy arrangement (chi = 0.3, rho_O = 0.2) against its paired fluid in every stage that compared them,',
             '# and of the stealthy with its hyperuniformity removed above L a (stage T4) against the stealthy; written by scripts/tables/make_effects.py.',
             '# effect = stealthy / fluid - 1 (no HU: lr / stealthy - 1), in percent; lo and hi: 95 % interval, from the interval of the source.',
             '# n: arrangements per class (stealthy/fluid when two numbers), runs where marked, or the total of both classes where the source gives only a total.',
             '# (*) interval built from the two class half-widths in quadrature, without the uncertainty of the denominator.',
             '# regime | observable | effect | lo | hi | n | source']
    for regime, name, (m, lo, hi), n, source in rows:
        lines.append(f'{regime} | {name} | {m:+.2f} | {lo:+.2f} | {hi:+.2f} | {n} | {source}')
    out.write_text('\n'.join(lines) + '\n')
    print(f'wrote {out} ({len(rows)} rows)')


if __name__ == '__main__':
    main()
