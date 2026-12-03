#!/usr/bin/env python3
"""Check that the persistence bars of the height filtration are the V traps counted directly (stage T2).

    check_trap_count.py ARRAYS_DIR [ARRAYS_DIR ...] [--p2d PERSISTENCE2D] [--array-stats ARRAY_STATS] [--jobs N] [--output FILE]

The V traps of an arrangement are the local minima of the height filtration {y <= h} of the region accessible to the centre of
a grain (d = 1). For every .obs file below the given directories (the directories called inputs/ or stats/ are skipped; the
arrangements of the T1 families are runs/arrays/t1/rho0.1 and runs/arrays/t1/rho0.2, 482 files) this counts

  traps  the V traps of bin/array_stats --grain 1 --trap-sites (open in y, as the grains see them)
  bars   the H0 bars of persistence2D (filtration height_exact), finite and essential together

and reports the files in which the two differ and the totals. On the 482 T1 arrangements the V traps are 142 294, and
they equal finite plus essential bars in every file; the finite bars alone are fewer (140 620) because in 191 files
(mostly RSA and perturbed lattices) some basins are never joined to a lower one and their bar is essential. A table with one row per file is
written to --output (file name relative to the parent of the directory given, traps, finite bars, essential bars). Exit status 1 if some file differs. persistence2D is the
program built by scripts/setup_external.sh.
"""
import argparse
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
from hgpaths import BIN, P2D  # noqa: E402


def count_traps(array_stats, path):
    out = subprocess.run([array_stats, '--grain', '1', '--trap-sites', str(path)], capture_output=True, text=True, check=True).stdout
    n, inside = 0, False
    for line in out.splitlines():
        if line.startswith('# block:'):
            inside = line.split()[2] == 'trap_sites'
        elif inside and line.strip() and not line.startswith('#'):
            n += 1
    return n


def count_bars(p2d, files):
    """{file: (finite H0 bars, essential H0 bars)} from one persistence2D call over all files."""
    with tempfile.TemporaryDirectory() as t:
        t = Path(t)
        (t / 'p.in').write_text(f'filtration: height_exact\nbars_file: {t}/bars.csv\nbetti_file:\nsummary_file: {t}/summary.csv\n')
        subprocess.run([p2d, str(t / 'p.in'), *map(str, files)], check=True, capture_output=True)
        out = {str(f): [0, 0] for f in files}
        for line in (t / 'bars.csv').read_text().splitlines():
            if line.startswith('#') or line.startswith('file,'):
                continue
            f = line.split(',')
            if f[1] == '0':
                out[f[0]][f[5] == '1'] += 1
    return {k: tuple(v) for k, v in out.items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('arrays', nargs='+')
    ap.add_argument('--p2d', default=str(P2D))
    ap.add_argument('--array-stats', default=str(BIN / 'array_stats'))
    ap.add_argument('--jobs', type=int, default=8)
    ap.add_argument('--output')
    a = ap.parse_args()
    found = sorted((f, str(f.relative_to(Path(d).resolve().parent))) for d in a.arrays for f in Path(d).resolve().rglob('*.obs')
                   if not {'inputs', 'stats'} & set(f.relative_to(Path(d).resolve()).parts))
    files = [f for f, _ in found]
    name = dict(found)
    if not files:
        sys.exit('no .obs files found')
    with ThreadPoolExecutor(a.jobs) as ex:
        traps = list(ex.map(lambda f: count_traps(a.array_stats, f), files))
    bars = count_bars(a.p2d, files)
    rows = [(f, t, *bars[str(f)]) for f, t in zip(files, traps)]
    bad = [r for r in rows if r[1] != r[2] + r[3]]
    print(f'{len(rows)} arrangements, {sum(r[1] for r in rows)} V traps, {sum(r[2] for r in rows)} finite bars, '
          f'{sum(r[3] for r in rows)} essential bars')
    print(f'{len(bad)} arrangements with traps != finite + essential bars')
    for f, t, b, e in bad[:10]:
        print(f'  {f}: {t} traps, {b} finite, {e} essential')
    if a.output:
        head = ('# V traps against persistence bars of every arrangement found (scripts/t2/check_trap_count.py)\n'
                '# traps: V traps of array_stats --grain 1 --trap-sites; bars: H0 bars of persistence2D, filtration height_exact\n'
                '# (finite and essential); file names are relative to the parent of the directory given\n'
                '# columns: file traps finite_bars essential_bars\n')
        Path(a.output).write_text(head + ''.join(f'{name[f]} {t} {b} {e}\n' for f, t, b, e in rows))
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
