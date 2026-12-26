#!/usr/bin/env python3
"""Keppler board: the input files are those of the runs of the paper (hashes of their bodies), the simulator accepts the five configurations, and the
analysis gives the known answer on synthetic exits.

    test_keppler.py REPO_ROOT BIN_DIR

Exit code 77 (skipped) when scipy is missing.
"""
import re
import subprocess
import sys
import tempfile
from pathlib import Path

root, bindir = (Path(p).resolve() for p in sys.argv[1:3])
try:
    import numpy as np
    import scipy  # noqa: F401
except ImportError:
    print('numpy or scipy not available: skipped')
    sys.exit(77)
sys.path.insert(0, str(root / 'scripts' / 'keppler'))
import analyze  # noqa: E402

OBSTACLES = '8d72f600'
CONFIGURATIONS = {'base': ([], '88133331'), 'narrow': (['--edge', 'narrow'], 'bf002171'), 'wide': (['--edge', 'wide'], None),
                  'pour2': (['--load', 'pour', '--feed', '2'], '721f6b38'), 'pour20': (['--load', 'pour', '--feed', '20'], '721f6b38')}
failures = 0


def expect(cond, what):
    global failures
    print(('ok    ' if cond else 'FAIL  ') + what)
    failures += not cond


def body_hash(path):
    return re.search(r'^# sha256_body: (\w+)', path.read_text(), re.M)[1]


with tempfile.TemporaryDirectory() as tmp:
    tmp = Path(tmp)
    for name, (options, shapes) in CONFIGURATIONS.items():
        d = tmp / name
        subprocess.run([sys.executable, root / 'scripts/keppler/make_inputs.py', d, '--seed', '1', *options], check=True, capture_output=True)
        expect(body_hash(next(d.glob('*.obs'))).startswith(OBSTACLES), f'{name}: obstacle file')
        if shapes:
            expect(body_hash(next(d.glob('*.shapes'))).startswith(shapes), f'{name}: shapes file')
        r = subprocess.run([bindir / 'hyperGalton2D', '--check', 'params.in'], cwd=d, capture_output=True, text=True)
        expect(r.returncode == 0, f'{name}: accepted by the simulator {r.stderr[-200:]}')
    # the analysis on synthetic exits: every bin the same number of grains
    for name, first in analyze.SEEDS.items():
        for s in range(first, first + 10):
            d = tmp / 'runs' / name / f's{s}'
            d.mkdir(parents=True)
            rows = np.zeros((1000, 5))
            rows[:, 4] = np.arange(1000) % 16
            np.savetxt(d / 'bins.dat', rows)
    f = analyze.fractions(tmp / 'runs', 'base')
    expect(f.shape == (16, 10) and np.allclose(f.sum(0), 1), 'fractions: 16 bins, 10 repetitions, sum 1')
    sd = analyze.moments(np.full(16, 1 / 16))[0]
    expect(abs(sd - np.sqrt((16 ** 2 - 1) / 12)) < 1e-12, 'moments: standard deviation of a uniform distribution')
    t, p = analyze.profile_test(f + 1e-3 * np.random.default_rng(1).random(f.shape), f + 1e-3 * np.random.default_rng(2).random(f.shape), 200)
    expect(p > 0.01, 'profile test: no difference between equal samples')
sys.exit(1 if failures else 0)
