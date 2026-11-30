#!/usr/bin/env python3
"""Locations used by the analysis and generation scripts.

Every script that needs a data table, a run directory or an executable takes it from here, so
that the layout can be changed without editing code. Defaults assume the layout of the repository:

    DATA        <repo>/data                  expected-result tables, one directory per stage
                                             (override: environment variable HG_DATA)
    RUNS        <repo>/runs                  arrangements, sweeps and run outputs (HG_RUNS)
    BIN         <repo>/bin                   executables of the build (HG_BIN)
    BIN_STATIC  <repo>/bin-static            static executables for a cluster (HG_BIN_STATIC)
    HYPER2D     external/build/hyperuniform2D/hyper2D            (environment variable HYPER2D)
    P2D         external/build/persistence2D/persistence2D       (environment variable P2D)
    BRUNO_DATA  <DATA>/g1_bruno2003          digitised data of Bruno et al. (HG_BRUNO_DATA)
    FIGURES     <repo>/figures               output of scripts/figures/figures.py (HG_FIGURES)

The two external programs are built by scripts/setup_external.sh. Sweep files (scripts/sweeps/*.toml)
may use ${HG_RUNS}, ${HG_DATA}, ${HG_BIN}, ${HG_BIN_STATIC}, ${HG_FIGURES} and ${HG_ROOT}; scripts/launch.py expands
them with expand() below.

    python3 scripts/hgpaths.py      # print the resolved locations
"""
import os
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def _path(var, default):
    value = os.environ.get(var)
    return Path(value).expanduser().resolve() if value else Path(default)


DATA = _path('HG_DATA', ROOT / 'data')
RUNS = _path('HG_RUNS', ROOT / 'runs')
BIN = _path('HG_BIN', ROOT / 'bin')
BIN_STATIC = _path('HG_BIN_STATIC', ROOT / 'bin-static')
HYPER2D = _path('HYPER2D', ROOT / 'external' / 'build' / 'hyperuniform2D' / 'hyper2D')
P2D = _path('P2D', ROOT / 'external' / 'build' / 'persistence2D' / 'persistence2D')
BRUNO_DATA = _path('HG_BRUNO_DATA', DATA / 'g1_bruno2003')
FIGURES = _path('HG_FIGURES', ROOT / 'figures')
EXAMPLES = ROOT / 'examples'

_VARIABLES = {'HG_ROOT': ROOT, 'HG_DATA': DATA, 'HG_RUNS': RUNS, 'HG_BIN': BIN, 'HG_BIN_STATIC': BIN_STATIC, 'HG_FIGURES': FIGURES}


def expand(text):
    """Replace ${HG_ROOT}, ${HG_DATA}, ${HG_RUNS}, ${HG_BIN}, ${HG_BIN_STATIC} and ${HG_FIGURES} in a string."""
    return re.sub(r'\$\{(HG_[A-Z_]+)\}', lambda m: str(_VARIABLES[m.group(1)]) if m.group(1) in _VARIABLES else m.group(0),
                  text)


def require(path, what):
    """Return path as a Path, or exit with a message that says what is missing and how to get it."""
    path = Path(path)
    if not path.exists():
        raise SystemExit(f'{what} not found: {path}')
    return path


if __name__ == '__main__':
    for name in ('ROOT', 'DATA', 'RUNS', 'BIN', 'BIN_STATIC', 'HYPER2D', 'P2D', 'BRUNO_DATA', 'FIGURES'):
        print(f'{name:11s} {globals()[name]}')
