#!/usr/bin/env python3
"""End-to-end test of scripts/launch.py on a tiny sweep, run locally (no SLURM).

    test_launch.py REPO_ROOT BIN_DIR

Two lattices (two conditions) x 2 seeds x 2 restitutions, 20 grains each: generate, a dry-run
submission split by max_array, a local run, resume (nothing left to run), a failed and a
truncated run that are re-run, stale runs after a parameter change, aggregation, and rejection
of a duplicate arrangement.
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

root, bindir = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
launch = root / 'scripts' / 'launch.py'
failures = 0


def run(*args, ok=True, env=None):
    r = subprocess.run([sys.executable, str(launch), *map(str, args)], capture_output=True, text=True, env=env)
    if ok and r.returncode != 0:
        sys.exit(f'launch.py {" ".join(map(str, args))} failed:\n{r.stdout}\n{r.stderr}')
    return r


def expect(cond, what):
    global failures
    print(('ok    ' if cond else 'FAIL  ') + what)
    failures += not cond


def totals(sweep, env=None):
    line = run(sweep, 'status', env=env).stdout.strip().splitlines()[-1].split()
    return dict(zip(('done', 'queued', 'running', 'pending', 'stale', 'failed', 'truncated'),
                    map(int, line[1:])))


with tempfile.TemporaryDirectory() as tmp:
    tmp = Path(tmp)
    (tmp / 'arr').mkdir()
    subprocess.run([bindir / 'make_lattice', '--spacing', '2.2', '--radius', '0.2', '--columns', '8',
                    '--rows', '8', '--output', tmp / 'arr' / 'b.obs'], check=True, capture_output=True)
    (tmp / 'arr' / 'a.obs').write_bytes((root / 'examples/example_obstacles.obs').read_bytes())
    sweep = tmp / 'sweep.toml'
    text = f'''base = "{root}/examples/params.in"
output = "out"
binary = "{bindir}/hyperGalton2D"
galton_stats = "{bindir}/galton_stats"
[arrays]
files = ["arr/*.obs"]
seeds_per_array = 2
[fixed]
n_grains = 20
sample_depths = [2, 4]
[sweep]
restitution_obstacle = [0.3, 0.5]
[slurm]
max_array = 3
runs_per_task = 2
[collect]
options = ["--bootstrap", "20", "--inner", "10"]
'''
    sweep.write_text(text)
    out = tmp / 'out'

    r = run(sweep, 'generate')
    expect('8 runs in 4 conditions' in r.stdout, 'generate: 8 runs in 4 conditions')
    names = sorted(p.name for p in (out / 'runs').iterdir())
    expect(all(re.fullmatch(r'lattice_rho[0-9.]+_Lx[0-9.]+_restitution_obstacle0\.[35]_arr[0-9a-f]{8}_seed[01]', n)
               for n in names), 'run names follow <class>_rho_Lx_<sweep>_arr<sha8>_seed<k>')
    params = (out / 'runs' / names[0] / 'params.in').read_text()
    expect('n_grains: 20' in params and 'output_dir: .' in params, 'params.in carries [fixed] and forced keys')

    # SLURM states with a fake sbatch (job ids 555, 556) and a fake squeue: in job 555 (two runs per
    # task) element 0 runs (its first run started, its second waits its turn) and element 1 is
    # pending; element 2 and job 556 are gone from the queue.
    fake = tmp / 'fakebin'
    fake.mkdir()
    (fake / 'sbatch').write_text('#!/bin/sh\nn=$(cat "$0.n" 2>/dev/null || echo 555); echo $((n + 1)) > "$0.n"; '
                                 'echo $n\n')
    (fake / 'squeue').write_text(f'#!/bin/sh\ncat {tmp}/queue.txt\n')
    for f in ('sbatch', 'squeue'):
        (fake / f).chmod(0o755)
    env = dict(os.environ, PATH=f'{fake}:{os.environ["PATH"]}')
    (tmp / 'queue.txt').write_text('555_0 R\n555_1 PD\n')
    run(sweep, 'submit', env=env)
    b = sorted((out / 'batches').iterdir())[0]
    tasks = (b / 'tasks.txt').read_text().split()
    Path(tasks[0], 'started').write_text('555_0 host date\n')
    t = totals(sweep, env)
    expect(t['running'] == 1 and t['queued'] == 3 and t['pending'] == 4,
           f'squeue: 1 running, 1 waiting in its task + 2 in a pending element queued, 4 gone ({t})')
    Path(tasks[1], 'failed').write_text('exit 1, job 555_0, host h, date\n')
    t = totals(sweep, env)
    expect(t['failed'] == 1 and t['queued'] == 2, 'a failure inside the running element is failed')
    Path(tasks[2], 'failed').write_text('exit 1, job 400_3, host h, date\n')
    t = totals(sweep, env)
    expect(t['failed'] == 1 and t['queued'] == 2, 'an old failure resubmitted in a pending element is queued')
    for d in tasks[:3]:
        for f in ('started', 'failed'):
            Path(d, f).unlink(missing_ok=True)
    shutil.rmtree(out / 'batches')

    r = run(sweep, 'submit', '--dry-run')
    batches = sorted((out / 'batches').iterdir())
    expect(len(batches) == 2, 'dry run: 8 runs, 2 per task, at most 3 tasks per array -> 2 arrays')
    sub = (batches[0] / 'submit.sh').read_text()
    expect('#SBATCH --array=0-2' in sub and '#SBATCH --partition=general' in sub
           and '--time=24:00:00' in sub and '__' not in sub, 'submit.sh filled from the template')
    for b in batches:
        for f in b.iterdir():
            if f.is_file():
                f.unlink()
        for f in (b / 'logs').iterdir():
            f.unlink()
        (b / 'logs').rmdir()
        b.rmdir()

    run(sweep, 'local', '-j', '4')
    expect(totals(sweep)['done'] == 8, 'local: 8 done')
    expect('nothing to run' in run(sweep, 'local').stdout, 'resume: nothing left to run')

    d0, d1 = out / 'runs' / names[0], out / 'runs' / names[1]
    (d0 / 'done').unlink()
    (d0 / 'started').write_text('local_0 host date\n')
    (d1 / 'done').unlink()
    (d1 / 'failed').write_text('exit 1\n')
    t = totals(sweep)
    expect(t['truncated'] == 1 and t['failed'] == 1 and t['done'] == 6, 'status: truncated and failed')
    expect('2 done, 0 failed' in run(sweep, 'local').stdout, 'local re-runs only the two broken runs')

    r = run(sweep, 'collect')
    stats = sorted((out / 'collect').glob('*.stats'))
    expect(len(stats) == 4 and all('# arrangements: 1' in s.read_text() for s in stats),
           'collect: one table per condition')
    arrs = sorted((out / 'collect').glob('*.arr'))
    expect(len(arrs) == 4 and all('# columns: sha256_body n observable where value se' in a.read_text()
                                  for a in arrs), 'collect: one per-arrangement table per condition')
    expect(run(sweep, 'collect').stdout.count('up to date') == 4, 'collect: up to date on a second call')

    sweep.write_text(text.replace('n_grains = 20', 'n_grains = 21'))
    run(sweep, 'generate')
    expect(totals(sweep)['stale'] == 8, 'a parameter change makes every run stale')
    sweep.write_text(text)
    run(sweep, 'generate')
    expect(totals(sweep)['done'] == 8, 'restoring the parameters restores the stamps')

    tar = tmp / 'res.tar.xz'
    r = run(sweep, 'pack', '--to', tar)
    members = subprocess.run(['tar', '-tJf', tar], capture_output=True, text=True, check=True).stdout.split()
    expect(sum(m.endswith('/trajectories.dat') for m in members) == 8 and 'out/status.txt' in members
           and sum(m.endswith('.stats') for m in members) == 4 and not any('/bin/' in m for m in members),
           'pack: trajectories, status, collect tables, no executables')
    run(sweep, 'pack', '--light', '--to', tar)
    members = subprocess.run(['tar', '-tJf', tar], capture_output=True, text=True, check=True).stdout.split()
    expect(not any(m.endswith('trajectories.dat') for m in members) and
           sum(m.endswith('/done') for m in members) == 8, 'pack --light: stamps and logs, no trajectories')

    b = subprocess.run([sys.executable, root / 'scripts' / 'bundle.py', sweep, tmp / 'bundles', '--name', 'bt',
                        '--allow-dynamic'], capture_output=True, text=True)
    expect(b.returncode == 0 and (tmp / 'bundles' / 'bt.tar.gz').exists(), 'bundle.py writes the bundle')
    bt = tmp / 'bundles' / 'bt'
    g = subprocess.run([sys.executable, bt / 'scripts' / 'launch.py', bt / 'sweep.toml', 'generate'],
                       capture_output=True, text=True)
    expect(g.returncode == 0 and '8 runs in 4 conditions' in g.stdout, 'the bundled sweep generates on its own')

    # Seeds per group of files: a.obs keeps the default 2, b.obs gets 3 (x 2 restitutions).
    sweep2 = tmp / 'sweep2.toml'
    sweep2.write_text(text.replace('files = ["arr/*.obs"]', 'files = ["arr/a.obs", {glob = "arr/b.obs", '
                                   'seeds_per_array = 3}]').replace('output = "out"', 'output = "out2"'))
    r = run(sweep2, 'generate')
    seeds_b = sorted(p.name.rsplit('_', 1)[1] for p in (tmp / 'out2' / 'runs').iterdir() if '_Lx17.6' in p.name)
    expect('10 runs in 4 conditions' in r.stdout and seeds_b == ['seed0', 'seed0', 'seed1', 'seed1', 'seed2', 'seed2'],
           f'seeds_per_array per group of files: 2 + 3 seeds, 10 runs ({seeds_b})')
    b = subprocess.run([sys.executable, root / 'scripts' / 'bundle.py', sweep2, tmp / 'bundles', '--name', 'bt2',
                        '--allow-dynamic'], capture_output=True, text=True)
    bt2 = tmp / 'bundles' / 'bt2'
    g = subprocess.run([sys.executable, bt2 / 'scripts' / 'launch.py', bt2 / 'sweep.toml', 'generate'],
                       capture_output=True, text=True)
    expect(b.returncode == 0 and (bt2 / 'obstacles' / 'seeds3' / 'b.obs').exists() and
           '10 runs in 4 conditions' in g.stdout, 'bundle.py keeps the seeds of each group')

    # A label tells apart two families of one class in one box: a.obs and b.obs become two conditions.
    sweep3 = tmp / 'sweep3.toml'
    sweep3.write_text(text.replace('files = ["arr/*.obs"]', 'files = [{glob = "arr/a.obs", label = "x0.1"}, '
                                   '{glob = "arr/b.obs", label = "x0.3"}]').replace('output = "out"', 'output = "out3"'))
    r = run(sweep3, 'generate')
    conds = sorted({p.name.split('_arr')[0] for p in (tmp / 'out3' / 'runs').iterdir()})
    expect(r.returncode == 0 and any(c.split('_')[0].endswith('-x0.1') for c in conds)
           and any(c.split('_')[0].endswith('-x0.3') for c in conds), f'labels name the conditions ({conds})')
    b = subprocess.run([sys.executable, root / 'scripts' / 'bundle.py', sweep3, tmp / 'bundles', '--name', 'bt3',
                        '--allow-dynamic'], capture_output=True, text=True)
    bt3 = tmp / 'bundles' / 'bt3'
    g = subprocess.run([sys.executable, bt3 / 'scripts' / 'launch.py', bt3 / 'sweep.toml', 'generate'],
                       capture_output=True, text=True)
    conds3 = sorted({p.name.split('_arr')[0] for p in (bt3 / 'runs' / 'bt3' / 'runs').iterdir()}) \
        if (bt3 / 'runs' / 'bt3' / 'runs').exists() else []
    expect(b.returncode == 0 and g.returncode == 0 and (bt3 / 'obstacles' / 'seeds2_x0.1' / 'a.obs').exists()
           and conds3 == conds, f'bundle.py keeps the labels ({b.stderr.strip()} {g.stderr.strip()} {conds3})')
    bad = tmp / 'sweep4.toml'
    bad.write_text(text.replace('files = ["arr/*.obs"]', 'files = [{glob = "arr/a.obs", label = "x_1"}]')
                   .replace('output = "out"', 'output = "out4"'))
    r = run(bad, 'generate', ok=False)
    expect(r.returncode != 0 and 'label' in r.stderr, 'a label with other characters is rejected')

    # Per-table params: one arrangement in two tables (different labels) with different parameters.
    sweep5 = tmp / 'sweep5.toml'
    sweep5.write_text(text.replace('files = ["arr/*.obs"]', 'files = [{glob = "arr/a.obs", label = "p1", params = {max_time = 7}}, '
                                   '{glob = "arr/a.obs", label = "p2", params = {max_time = 9}}]')
                      .replace('output = "out"', 'output = "out5"'))
    r = run(sweep5, 'generate')
    dirs = sorted((tmp / 'out5' / 'runs').iterdir()) if (tmp / 'out5' / 'runs').exists() else []
    mt = {d.name.split('_')[0].split('-')[-1]: [l for l in (d / 'params.in').read_text().splitlines() if l.startswith('max_time:')]
          for d in dirs}
    expect(r.returncode == 0 and len({d.name.split('_')[0] for d in dirs}) == 2
           and mt.get('p1') == ['max_time: 7'] and mt.get('p2') == ['max_time: 9'], f'per-table params ({mt})')
    b = subprocess.run([sys.executable, root / 'scripts' / 'bundle.py', sweep5, tmp / 'bundles', '--name', 'bt5',
                        '--allow-dynamic'], capture_output=True, text=True)
    bt5 = tmp / 'bundles' / 'bt5'
    g = subprocess.run([sys.executable, bt5 / 'scripts' / 'launch.py', bt5 / 'sweep.toml', 'generate'],
                       capture_output=True, text=True)
    d5 = sorted((bt5 / 'runs' / 'bt5' / 'runs').iterdir()) if (bt5 / 'runs' / 'bt5' / 'runs').exists() else []
    mt5 = {d.name.split('_')[0].split('-')[-1]: [l for l in (d / 'params.in').read_text().splitlines() if l.startswith('max_time:')]
           for d in d5}
    expect(b.returncode == 0 and g.returncode == 0 and mt5 == mt, f'bundle.py keeps per-table params ({b.stderr.strip()} {mt5})')
    bad = tmp / 'sweep6.toml'
    bad.write_text(text.replace('files = ["arr/*.obs"]', 'files = [{glob = "arr/a.obs", label = "p1", params = {seed = 3}}]')
                   .replace('output = "out"', 'output = "out6"'))
    r = run(bad, 'generate', ok=False)
    expect(r.returncode != 0 and 'set by the launcher' in r.stderr, 'params cannot set a launcher key')

    # ${HG_RUNS} and ${HG_BIN} in a sweep file are expanded from the environment (scripts/hgpaths.py).
    (tmp / 'rs' / 'arrs').mkdir(parents=True)
    (tmp / 'rs' / 'arrs' / 'a.obs').write_bytes((root / 'examples/example_obstacles.obs').read_bytes())
    vsweep = tmp / 'sweep7.toml'
    vsweep.write_text(text.replace('files = ["arr/*.obs"]', 'files = ["${HG_RUNS}/arrs/*.obs"]')
                      .replace('output = "out"', 'output = "${HG_RUNS}/vars"')
                      .replace(f'binary = "{bindir}/hyperGalton2D"', 'binary = "${HG_BIN}/hyperGalton2D"')
                      .replace(f'galton_stats = "{bindir}/galton_stats"', 'galton_stats = "${HG_BIN}/galton_stats"'))
    r = run(vsweep, 'generate', env=dict(os.environ, HG_RUNS=str(tmp / 'rs'), HG_BIN=str(bindir)))
    expect('4 runs' in r.stdout and (tmp / 'rs' / 'vars' / 'runs').is_dir(), 'sweep file variables ${HG_RUNS}, ${HG_BIN} are expanded')

    (tmp / 'arr' / 'c.obs').write_bytes((tmp / 'arr' / 'a.obs').read_bytes())
    r = run(sweep, 'generate', ok=False)
    expect(r.returncode != 0 and 'duplicate arrangement' in r.stderr, 'duplicate arrangement rejected')

sys.exit(1 if failures else 0)
