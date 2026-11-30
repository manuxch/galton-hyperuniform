#!/usr/bin/env python3
"""Figure and table scripts: every figure is drawn from data/ alone, the summary table of Fig. 7 is rebuilt from the tables of the
stages, and the producers of the tables answer --help.

    test_figures.py REPO_ROOT

Exit code 77 (skipped) when matplotlib or scipy is missing.
"""
import os
import subprocess
import sys
import tempfile
from pathlib import Path

root = Path(sys.argv[1]).resolve()
try:
    import matplotlib  # noqa: F401
    import scipy  # noqa: F401
except ImportError:
    print('matplotlib or scipy not available: skipped')
    sys.exit(77)

failures = 0


def expect(cond, what):
    global failures
    print(('ok    ' if cond else 'FAIL  ') + what)
    failures += not cond


def run(args, env_extra=None):
    env = {k: v for k, v in os.environ.items() if not k.startswith('HG_')}
    env.update(env_extra or {})
    return subprocess.run([sys.executable, *map(str, args)], capture_output=True, text=True, env=env, cwd=tempfile.gettempdir())


with tempfile.TemporaryDirectory() as tmp:
    tmp = Path(tmp)
    # The summary table of Fig. 7 is rebuilt from the stage tables and equals the stored one.
    r = run([root / 'scripts' / 'tables' / 'make_effects.py', '--output', tmp / 'effects.txt'])
    expect(r.returncode == 0, 'make_effects.py runs')
    expect((tmp / 'effects.txt').read_text() == (root / 'data' / 'summary' / 'effects.txt').read_text(),
           'make_effects.py reproduces data/summary/effects.txt')
    rows = [l for l in (tmp / 'effects.txt').read_text().splitlines() if l and not l.startswith('#')]
    expect(len(rows) == 11 and {l.split('|')[0].strip() for l in rows} == {'dilute', 'dense', 'no HU'},
           'effects.txt: 11 rows in the regimes dilute, dense and no HU')
    # All figures from data/ alone, without the digitised points of Bruno et al.
    empty = tmp / 'no_bruno'
    empty.mkdir()
    r = run([root / 'scripts' / 'figures' / 'figures.py', '--out', tmp / 'figs'], {'HG_BRUNO_DATA': empty})
    expect(r.returncode == 0, 'figures.py draws every figure\n' + r.stderr[-400:])
    names = ['fig1_system', 'fig2_t1', 'fig3_self_averaging', 'fig4_t2', 'fig5_separation_mixing', 'fig6_dense_flow', 'fig7_summary',
             'figS1_contact', 'figS2_fluid_potential']
    for n in names:
        f = tmp / 'figs' / f'{n}.pdf'
        expect(f.exists() and f.read_bytes()[:4] == b'%PDF' and f.stat().st_size > 5000, f'{n}.pdf written')
    expect('notice' in r.stdout and 'Bruno' in r.stdout, 'Fig. S1 says that the digitised points are missing')
    r = run([root / 'scripts' / 'figures' / 'figures.py', '--out', tmp / 'figs', '9'])
    expect(r.returncode != 0, 'an unknown figure is refused')
    # The producers of the tables answer --help.
    for stage in ('fluid_control', 's1', 'b1', 'b1c', 't3', 't4', 't5', 't6', 't7', 't8', 'hp3', 'dense_flow'):
        r = run([root / 'scripts' / stage / 'tables.py', '--help'])
        expect(r.returncode == 0 and 'usage' in r.stdout.lower(), f'scripts/{stage}/tables.py --help')
sys.exit(1 if failures else 0)
