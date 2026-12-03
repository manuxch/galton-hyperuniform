#!/usr/bin/env python3
"""Stage T2: the V traps of an arrangement are the H0 bars of the height filtration.

    test_trap_count.py REPO_ROOT

1. data/t2/trap_count.txt (the stored table over the 482 T1 arrangements) is internally consistent: one row per file, traps equal
   finite plus essential bars in every row, and the totals are those quoted by scripts/t2/check_trap_count.py.
2. If persistence2D (external/build) and array_stats (bin/) are available, three seeded RSA arrangements are generated and checked
   with scripts/t2/check_trap_count.py: traps = bars in every file, and at least one has traps.

Part 2 is skipped (exit status still 0 if part 1 passes) when persistence2D is not built.
"""
import os
import subprocess
import sys
import tempfile
from pathlib import Path

root = Path(sys.argv[1]).resolve()
failures = 0


def expect(cond, what):
    global failures
    print(('ok    ' if cond else 'FAIL  ') + what)
    failures += not cond


rows = [l.split() for l in (root / 'data/t2/trap_count.txt').read_text().splitlines() if l.strip() and not l.startswith('#')]
traps, finite, essential = (sum(int(r[i]) for r in rows) for i in (1, 2, 3))
expect(len(rows) == 482 and len({r[0] for r in rows}) == 482, 'stored table has 482 distinct files')
expect(all(int(r[1]) == int(r[2]) + int(r[3]) for r in rows), 'stored table: traps = finite + essential bars in every row')
expect((traps, finite, essential) == (142294, 140620, 1674), f'stored totals {traps} {finite} {essential}')

env = {k: v for k, v in os.environ.items() if not k.startswith('HG_')}
p2d = Path(env.get('P2D', root / 'external/build/persistence2D/persistence2D'))
bindir = Path(env.get('HG_BIN', root / 'bin'))
if not p2d.exists() or not (bindir / 'array_stats').exists() or not (bindir / 'make_rsa').exists():
    print('persistence2D or the executables not available: part 2 skipped')
    sys.exit(1 if failures else 0)
with tempfile.TemporaryDirectory() as tmp:
    tmp = Path(tmp) / 'rsa'
    tmp.mkdir()
    for seed in (1, 2, 3):
        subprocess.run([bindir / 'make_rsa', '--lx', '40', '--ly', '30', '--n', '200', '--radius', '0.2', '--exclusion', '1.2',
                        '--seed', str(seed), '--created', '2026-01-01', '--output', tmp / f'rsa{seed}.obs'],
                       check=True, capture_output=True, env=env)
    r = subprocess.run([sys.executable, root / 'scripts/t2/check_trap_count.py', tmp, '--p2d', p2d, '--array-stats',
                        bindir / 'array_stats', '--jobs', '3', '--output', tmp.parent / 'out.txt'],
                       capture_output=True, text=True, env=env)
    print(r.stdout.strip())
    expect(r.returncode == 0, 'scripts/t2/check_trap_count.py: traps = bars on seeded RSA arrangements')
    out = [l.split() for l in (tmp.parent / 'out.txt').read_text().splitlines() if not l.startswith('#')]
    expect(len(out) == 3 and sum(int(o[1]) for o in out) > 0, 'three files and some traps')
sys.exit(1 if failures else 0)
