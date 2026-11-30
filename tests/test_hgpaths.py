#!/usr/bin/env python3
"""scripts/hgpaths.py: defaults inside the repository, overrides from the environment, ${HG_*} expansion.

    test_hgpaths.py REPO_ROOT
"""
import os
import subprocess
import sys
import tempfile
from pathlib import Path

root = Path(sys.argv[1]).resolve()
failures = 0


def show(env_extra):
    env = {k: v for k, v in os.environ.items() if not k.startswith('HG_') and k not in ('HYPER2D', 'P2D')}
    env.update(env_extra)
    out = subprocess.run([sys.executable, str(root / 'scripts' / 'hgpaths.py')], capture_output=True, text=True, env=env,
                         check=True).stdout
    return {line.split()[0]: line.split()[1] for line in out.splitlines()}


def expect(cond, what):
    global failures
    print(('ok    ' if cond else 'FAIL  ') + what)
    failures += not cond


d = show({})
expect(d['DATA'] == str(root / 'data') and d['RUNS'] == str(root / 'runs'), 'defaults: <repo>/data and <repo>/runs')
expect(d['BIN'] == str(root / 'bin') and d['BIN_STATIC'] == str(root / 'bin-static'), 'defaults: <repo>/bin and <repo>/bin-static')
expect(d['HYPER2D'].endswith('external/build/hyperuniform2D/hyper2D') and d['P2D'].endswith('external/build/persistence2D/persistence2D'),
       'defaults: the external programs built by scripts/setup_external.sh')
with tempfile.TemporaryDirectory() as tmp:
    d = show({'HG_DATA': tmp + '/d', 'HG_RUNS': tmp + '/r', 'HG_BIN': tmp + '/b', 'HYPER2D': tmp + '/h', 'P2D': tmp + '/p'})
    expect((d['DATA'], d['RUNS'], d['BIN'], d['HYPER2D'], d['P2D']) ==
           (str(Path(tmp).resolve() / 'd'), str(Path(tmp).resolve() / 'r'), str(Path(tmp).resolve() / 'b'),
            str(Path(tmp).resolve() / 'h'), str(Path(tmp).resolve() / 'p')), 'environment variables override the defaults')
    sys.path.insert(0, str(root / 'scripts'))
    os.environ['HG_RUNS'] = tmp + '/r'
    import hgpaths
    expect(hgpaths.expand('${HG_RUNS}/arrays/*.obs') == str(Path(tmp).resolve() / 'r') + '/arrays/*.obs', '${HG_RUNS} is expanded')
    expect(hgpaths.expand('${HG_OTHER}/x') == '${HG_OTHER}/x', 'an unknown variable is left alone')
sys.exit(1 if failures else 0)
