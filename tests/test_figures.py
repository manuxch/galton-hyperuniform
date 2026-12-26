#!/usr/bin/env python3
"""Figure and table scripts: every figure is drawn from data/ alone, the table of runs adds up, and the producers of the tables answer
--help.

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
    r = run([root / 'scripts' / 'tables' / 'make_runs_table.py'])
    expect(r.returncode == 0 and 'total & 10815 & $1.43\\times10^7$' in r.stdout, 'make_runs_table.py gives the printed total')
    # All figures from data/ alone, without the digitised points of Bruno et al.
    empty = tmp / 'no_bruno'
    empty.mkdir()
    r = run([root / 'scripts' / 'figures' / 'figures.py', '--out', tmp / 'figs'], {'HG_BRUNO_DATA': empty})
    expect(r.returncode == 0, 'figures.py draws every figure\n' + r.stderr[-400:])
    names = ['fig1_system', 'gm2_dispersion', 'gm3_widths', 'gm4_memory', 'gm5_transmission', 'gm7_piles', 'gm8_origin', 'figS1_contact', 'figS_keppler',
             'figS2_fluid_potential', 'fig_descriptors', 'gmS_trapped_sigma', 'fig3_self_averaging', 'gmS_exit_width', 'fig4_t2', 'fig_size_window']
    for n in names:
        f = tmp / 'figs' / f'{n}.pdf'
        expect(f.exists() and f.read_bytes()[:4] == b'%PDF' and f.stat().st_size > 5000, f'{n}.pdf written')
    f = tmp / 'figs' / 'fig_ex_lastframe.png'
    expect(f.exists() and f.read_bytes()[1:4] == b'PNG' and f.stat().st_size > 500000, 'fig_ex_lastframe.png written')
    expect('notice' in r.stdout and 'Bruno' in r.stdout, 'Fig. S1 says that the digitised points are missing')
    r = run([root / 'scripts' / 'figures' / 'figures.py', '--out', tmp / 'figs', '9'])
    expect(r.returncode != 0, 'an unknown figure is refused')
    # The producers of the tables answer --help.
    for stage in ('fluid_control', 's1', 'b1', 'b1c', 't3', 't4', 't5', 't6', 't7', 't8', 'hp3', 'dense_flow'):
        r = run([root / 'scripts' / stage / 'tables.py', '--help'])
        expect(r.returncode == 0 and 'usage' in r.stdout.lower(), f'scripts/{stage}/tables.py --help')
sys.exit(1 if failures else 0)
