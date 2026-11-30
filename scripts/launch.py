#!/usr/bin/env python3
"""Sweep launcher of hyperGalton2D for SLURM job arrays and for a workstation.

    launch.py SWEEP.toml generate          # run directories, each validated with --check
    launch.py SWEEP.toml submit [--dry-run]  # generate, then one job array per <= max_array tasks
    launch.py SWEEP.toml local [-j N]      # generate, then run the pending runs here
    launch.py SWEEP.toml status [--list STATE]
    launch.py SWEEP.toml collect [--partial]  # galton_stats per condition -> OUT/collect/
    launch.py SWEEP.toml pack [--light] [--to F]  # results -> OUT-results-DATE.tar.xz, to bring home
    launch.py SWEEP.toml cost                 # runs, trajectories and core-hours

The sweep file (scripts/sweep_example.toml) declares a base parameter file, the obstacle files,
the seeds per arrangement, fixed values and a Cartesian product of values. Relative paths are
taken relative to the sweep file; ${HG_RUNS}, ${HG_DATA}, ${HG_BIN}, ${HG_BIN_STATIC} and ${HG_ROOT}
are expanded (scripts/hgpaths.py). Layout of the output directory OUT:

    OUT/bin/                 frozen copies of hyperGalton2D and galton_stats (--update-binary)
                             and of scripts/slurm/run_task.sh
    OUT/sweep.toml           copy of the sweep file
    OUT/manifest.dat         one line per run: name, condition, obstacle file, sha256_body, seed
    OUT/runs/<name>/         params.in, params.sha256, and after the run log.out,
                             trajectories.dat, stdout.txt, stderr.txt and the stamps
    OUT/batches/<id>/        tasks.txt (run directories), submit.sh, jobid, logs/
    OUT/collect/<cond>.stats galton_stats of every run of a condition, <cond>.runs its inputs,
                             <cond>.arr the per-arrangement table (scripts/compare_classes.py)

Run names are <class>[-<label>]_rho<rho_O>_Lx<Lx>[_<key><value>...]_arr<sha8>_seed<k>, where
sha8 is the start of the obstacle file's sha256_body (stable when arrangements are added) and k
numbers the seeds of one arrangement. The condition is the name without _arr.._seed..; it is the
unit of aggregation. A files table may carry a label (letters, digits, dots), which tells apart
families of one class in one box, e.g. stealthy patterns of several chi: stealthy-chi0.1_rho0.2_... The seed passed to the simulator is seed_base + 1000 * (sha256_body mod
2^20) + k: different arrangements get different injection sequences, and the same arrangement
gets the same seeds in every point of [sweep] (common random numbers).

Resume: a run is done when its stamp `done` carries the parameter hash that hyperGalton2D --check
gives for its params.in (scripts/slurm/run_task.sh writes it). Regenerating with other values
makes the old stamps stale and those runs pending again; submit and local only run pending ones.
"""
import argparse
import hashlib
import itertools
import os
import re
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import hgpaths

try:
    import tomllib
except ModuleNotFoundError:  # Python < 3.11
    try:
        import tomli as tomllib
    except ModuleNotFoundError:
        sys.exit('launch.py: needs Python >= 3.11 (tomllib) or the tomli package')

HERE = Path(__file__).resolve().parent
FORCED = {'obstacle_file', 'seed', 'output_dir', 'log_file', 'trajectory_file'}
TOP_KEYS = {'base', 'output', 'binary', 'galton_stats', 'arrays', 'fixed', 'sweep', 'slurm', 'collect'}
SLURM_KEYS = {'template', 'job_name', 'partition', 'time', 'mem_per_cpu', 'max_array', 'runs_per_task',
              'max_running'}
STATES = ('done', 'queued', 'running', 'pending', 'stale', 'failed', 'truncated')


def die(msg):
    sys.exit(f'launch.py: {msg}')


# ------------------------------------------------------------------------------- sweep file
class Sweep:
    def __init__(self, path):
        self.path = Path(path).resolve()
        with open(self.path, 'rb') as f:
            spec = tomllib.load(f)
        unknown = set(spec) - TOP_KEYS
        if unknown:
            die(f'{path}: unknown keys {sorted(unknown)}')
        here = self.path.parent
        rel = lambda p: (here / hgpaths.expand(p)).resolve() if not Path(hgpaths.expand(p)).is_absolute() else Path(hgpaths.expand(p))
        self.base = rel(spec.get('base', str(hgpaths.EXAMPLES / 'params.in')))
        if 'output' not in spec:
            die(f'{path}: missing "output"')
        self.out = rel(spec['output'])
        self.binary = rel(spec.get('binary', hgpaths.BIN / 'hyperGalton2D'))
        self.galton_stats = rel(spec.get('galton_stats', hgpaths.BIN / 'galton_stats'))
        arrays = spec.get('arrays', {})
        unknown = set(arrays) - {'files', 'seeds_per_array', 'seed_base'}
        if unknown:
            die(f'{path}: [arrays] unknown keys {sorted(unknown)}')
        self.seeds_per_array = int(arrays.get('seeds_per_array', 1))
        self.seed_base = int(arrays.get('seed_base', 1))
        # files: globs, or tables {glob = "...", seeds_per_array = N, label = "...", params = {...}} that override the
        # default seed count, add a family label to the condition and set parameters for those files only (over
        # [fixed]; a key of [sweep] cannot be set there). One arrangement may appear in two tables with different labels.
        self.files, self.seeds, self.labels, self.params = [], [], [], []
        for item in arrays.get('files', []):
            if isinstance(item, dict):
                bad = set(item) - {'glob', 'seeds_per_array', 'label', 'params'}
                if bad or 'glob' not in item:
                    die(f'{path}: [arrays] files: a table takes glob, seeds_per_array, label and params, not {sorted(item)}')
                pattern, seeds = item['glob'], int(item.get('seeds_per_array', self.seeds_per_array))
                label = str(item.get('label', ''))
                params = dict(item.get('params', {}))
                if params and not label:
                    die(f'{path}: [arrays] files: a table with params needs a label ({pattern})')
                if label and not re.fullmatch(r'[A-Za-z0-9.]+', label):
                    die(f'{path}: [arrays] files: label "{label}" may hold only letters, digits and dots')
            else:
                pattern, seeds, label, params = item, self.seeds_per_array, '', {}
            if not 1 <= seeds <= 1000:
                die(f'{path}: seeds_per_array must be in [1, 1000] ({pattern})')
            pattern = hgpaths.expand(pattern)
            p = Path(pattern)
            matches = sorted((here / p.parent if not p.is_absolute() else p.parent).glob(p.name))
            if not matches:
                die(f'{path}: [arrays] files: nothing matches {pattern}')
            self.files += [m.resolve() for m in matches]
            self.seeds += [seeds] * len(matches)
            self.labels += [label] * len(matches)
            self.params += [params] * len(matches)
        if not self.files:
            die(f'{path}: [arrays] files is empty')
        if len(set(zip(self.files, self.labels))) != len(self.files):
            die(f'{path}: [arrays] files: an obstacle file matches two patterns with the same label')
        self.fixed = spec.get('fixed', {})
        self.sweep = spec.get('sweep', {})
        for k in list(self.fixed) + list(self.sweep):
            if k in FORCED:
                die(f'{path}: "{k}" is set by the launcher')
        for prm in self.params:
            for k in prm:
                if k in FORCED or k in self.sweep:
                    die(f'{path}: [arrays] params: "{k}" is set by the launcher or by [sweep]')
        for k, v in self.sweep.items():
            if not isinstance(v, list) or not v:
                die(f'{path}: [sweep] {k} must be a non-empty list')
            if k in self.fixed:
                die(f'{path}: {k} is both in [fixed] and in [sweep]')
        self.slurm = {'template': str(HERE / 'slurm' / 'submit.tpl'), 'job_name': self.out.name,
                      'partition': 'general', 'time': '24:00:00', 'mem_per_cpu': '512M',
                      'max_array': 1001, 'runs_per_task': 1, 'max_running': 0}
        unknown = set(spec.get('slurm', {})) - SLURM_KEYS
        if unknown:
            die(f'{path}: [slurm] unknown keys {sorted(unknown)}')
        self.slurm.update(spec.get('slurm', {}))
        self.slurm['template'] = rel(self.slurm['template'])
        self.collect_options = [str(x) for x in spec.get('collect', {}).get('options', [])]


# ------------------------------------------------------------------------------- parameters
def text_value(v):
    if isinstance(v, bool):
        return 'true' if v else 'false'
    if isinstance(v, list):
        return ' '.join(text_value(x) for x in v)
    return str(v)


def name_value(v):
    s = text_value(v).replace(' ', '-')
    return re.sub(r'[^A-Za-z0-9.+-]', '', s)


def apply(base_lines, changes):
    """Parameter file with `changes` applied: a set key or a commented-out optional key
    ("# key: value") is replaced in place, any other key is appended."""
    pending = dict(changes)
    out = []
    for line in base_lines:
        m = re.match(r'^(#\s*)?([A-Za-z_][A-Za-z0-9_]*)\s*:', line)
        if m and m.group(2) in pending:
            k = m.group(2)
            out.append(f'{k}: {text_value(pending.pop(k))}')
        else:
            out.append(line)
    if pending:
        out.append('# --- Set by launch.py')
        out += [f'{k}: {text_value(v)}' for k, v in pending.items()]
    return '\n'.join(out) + '\n'


def check(binary, params):
    """hyperGalton2D --check: dictionary of the '# key: value' lines (params_sha256, obstacle
    summary); stops with the program's message on an invalid file."""
    r = subprocess.run([str(binary), '--check', str(params)], capture_output=True, text=True)
    if r.returncode != 0:
        die(f'{params}: --check failed:\n{(r.stderr or r.stdout).strip()}')
    info = {}
    for line in r.stdout.splitlines():
        m = re.match(r'^# ([A-Za-z_0-9]+): (.*)$', line)
        if m:
            info[m.group(1)] = m.group(2).strip()
    return info


# ------------------------------------------------------------------------------- generation
def sha_file(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def freeze_binaries(sw, update):
    bindir = sw.out / 'bin'
    bindir.mkdir(parents=True, exist_ok=True)
    for src in (sw.binary, sw.galton_stats):
        if not src.exists():
            die(f'{src}: not found')
        dst = bindir / src.name
        if dst.exists() and sha_file(dst) != sha_file(src):
            if not update:
                print(f'note: {dst} differs from {src}; the sweep keeps its frozen copy '
                      '(--update-binary to replace it)')
                continue
        if not dst.exists() or update:
            shutil.copy2(src, dst)
    shutil.copy2(HERE / 'slurm' / 'run_task.sh', bindir / 'run_task.sh')
    return bindir / sw.binary.name


def plan_runs(sw, binary, jobs):
    """The runs of the sweep: list of dicts (name, condition, dir, params text, obstacle info)."""
    base_lines = sw.base.read_text().splitlines()
    tmp = sw.out / '.check'
    tmp.mkdir(exist_ok=True)

    def obstacle_info(i_f):
        i, f = i_f
        p = tmp / f'obs{i}.in'
        p.write_text(apply(base_lines, {'obstacle_file': str(f), 'output_dir': '.'}))
        return check(binary, p)

    unique = list(dict.fromkeys(sw.files))   # an arrangement may appear in several tables (different labels)
    with ThreadPoolExecutor(jobs) as ex:
        by_file = dict(zip(unique, ex.map(obstacle_info, enumerate(unique))))
    infos = [by_file[f] for f in sw.files]
    seen = {}   # within one label, two files with the same body are a duplicate arrangement (across labels: the same one, reused)
    for f, label in dict.fromkeys(zip(sw.files, sw.labels)):
        key = (by_file[f]['obstacle_sha256_body'], label)
        if key in seen:
            die(f'{f} and {seen[key]} have the same sha256_body (duplicate arrangement)')
        seen[key] = f
    keys = list(sw.sweep)
    runs = []
    for values in itertools.product(*(sw.sweep[k] for k in keys)):
        point = dict(zip(keys, values))
        suffix = ''.join(f'_{k}{name_value(v)}' for k, v in point.items())
        for f, info, n_seeds, label, prm in zip(sw.files, infos, sw.seeds, sw.labels, sw.params):
            sha = info['obstacle_sha256_body']
            cls = info['obstacle_class'] + (f'-{label}' if label else '')
            cond = f"{cls}_rho{float(info['rho_O']):.4g}_Lx{float(info['Lx']):g}{suffix}"
            for k in range(n_seeds):
                seed = sw.seed_base + 1000 * (int(sha, 16) % (1 << 20)) + k
                name = f'{cond}_arr{sha[:8]}_seed{k}'
                changes = {**sw.fixed, **prm, **point, 'obstacle_file': str(f), 'seed': seed, 'output_dir': '.',
                           'log_file': 'log.out', 'trajectory_file': 'trajectories.dat'}
                runs.append(dict(name=name, cond=cond, dir=sw.out / 'runs' / name, obs=f, sha=sha, seed=seed,
                                 params=apply(base_lines, changes)))
    if len({r['name'] for r in runs}) != len(runs):
        die('two runs get the same name: check the [sweep] values')
    shutil.rmtree(tmp, ignore_errors=True)
    return runs


def generate(sw, update_binary=False, jobs=None):
    jobs = jobs or os.cpu_count() or 1
    sw.out.mkdir(parents=True, exist_ok=True)
    binary = freeze_binaries(sw, update_binary)
    shutil.copy2(sw.path, sw.out / 'sweep.toml')
    runs = plan_runs(sw, binary, jobs)

    def write(r):
        d = r['dir']
        d.mkdir(parents=True, exist_ok=True)
        p = d / 'params.in'
        h = d / 'params.sha256'
        if p.exists() and p.read_text() == r['params'] and h.exists():
            return 0
        p.write_text(r['params'])
        h.write_text(check(binary, p)['params_sha256'] + '\n')
        return 1

    with ThreadPoolExecutor(jobs) as ex:
        changed = sum(ex.map(write, runs))
    known = {r['name'] for r in runs}
    orphans = [d.name for d in (sw.out / 'runs').iterdir() if d.is_dir() and d.name not in known]
    with open(sw.out / 'manifest.dat', 'w') as f:
        f.write('# hyperGalton2D sweep manifest (launch.py)\n# columns: name condition obstacle_file '
                'sha256_body seed\n')
        for r in runs:
            f.write(f"{r['name']} {r['cond']} {r['obs']} {r['sha']} {r['seed']}\n")
    print(f'{len(runs)} runs in {len({r["cond"] for r in runs})} conditions under {sw.out}/runs '
          f'({changed} new or changed, checked with {binary})')
    if orphans:
        print(f'note: {len(orphans)} run directories are not in the sweep any more (left untouched), '
              f'e.g. {orphans[0]}')
    return runs, binary


# ------------------------------------------------------------------------------- state
def squeue_ids():
    """Array elements of this user known to SLURM: {'JOB_TASK': state}, or None without squeue."""
    if not shutil.which('squeue'):
        return None
    r = subprocess.run(['squeue', '-h', '-r', '-u', os.environ.get('USER', ''), '-o', '%i %t'],
                       capture_output=True, text=True)
    if r.returncode != 0:
        return None
    return dict(line.split()[:2] for line in r.stdout.splitlines() if line.strip())


def alive_runs(sw, queue):
    """{run directory: array element 'JOB_i'} for the elements that SLURM still holds (pending or
    running). A run there either runs now or waits its turn in its task (runs_per_task > 1)."""
    out = {}
    if not queue:
        return out
    bdir = sw.out / 'batches'
    if not bdir.exists():
        return out
    for b in sorted(bdir.iterdir()):  # later batches win
        jf = b / 'jobid'
        if not jf.exists():
            continue
        job = jf.read_text().strip()
        per = int((b / 'runs_per_task').read_text())
        tasks = (b / 'tasks.txt').read_text().splitlines()
        for i in range((len(tasks) + per - 1) // per):
            if f'{job}_{i}' in queue:
                for t in tasks[i * per:(i + 1) * per]:
                    out[t] = f'{job}_{i}'
    return out


def run_state(d, queue, alive):
    """State of one run directory and a short reason."""
    want = (d / 'params.sha256').read_text().strip() if (d / 'params.sha256').exists() else None
    done = (d / 'done').exists()
    if done and (d / 'done').read_text().split('\n', 1)[0] == want:
        return 'done', ''
    started_job = (d / 'started').read_text().split()[0] if (d / 'started').exists() else None
    if not done and not (d / 'failed').exists() and started_job and queue is not None and started_job in queue:
        return 'running', started_job
    failed = (d / 'failed').read_text().strip() if (d / 'failed').exists() else None
    elem = alive.get(str(d))
    if elem and not (failed and f'job {elem},' in failed):
        return 'queued', f'in {elem}' + (' (waiting its turn in the task)' if queue.get(elem) == 'R' else '')
    if done:
        return 'stale', 'done with other parameters'
    if failed:
        err = (d / 'stderr.txt').read_text().strip().splitlines() if (d / 'stderr.txt').exists() else []
        return 'failed', failed + (f' | {err[-1]}' if err else '')
    if started_job:
        if queue is None and not started_job.startswith('local'):
            return 'running', f'{started_job} (no squeue here to confirm)'
        return 'truncated', f'started by {started_job}, no stamp (time limit or node failure?)'
    return 'pending', ''


def states(sw, runs):
    queue = squeue_ids()
    alive = alive_runs(sw, queue)
    return [(r, *run_state(r['dir'], queue, alive)) for r in runs]


def status_text(sw, runs, show=None):
    st = states(sw, runs)
    conds = {}
    for r, s, _ in st:
        conds.setdefault(r['cond'], {k: 0 for k in STATES})[s] += 1
    w = max(len(c) for c in conds)
    lines = [f"{'condition':{w}s} " + ' '.join(f'{k:>9s}' for k in STATES)]
    for c, n in conds.items():
        lines.append(f'{c:{w}s} ' + ' '.join(f'{n[k]:9d}' for k in STATES))
    tot = {k: sum(n[k] for n in conds.values()) for k in STATES}
    lines.append(f"{'total':{w}s} " + ' '.join(f'{tot[k]:9d}' for k in STATES))
    if show:
        lines += [f"{s:9s} {r['name']}  {why}" for r, s, why in st if s == show]
    return '\n'.join(lines) + '\n'


def status(sw, runs, show):
    print(status_text(sw, runs, show), end='')


# ------------------------------------------------------------------------------- execution
def pending_dirs(sw, runs):
    return [r['dir'] for r, s, _ in states(sw, runs) if s in ('pending', 'stale', 'failed', 'truncated')]


def fill(template, values):
    text = template
    for k, v in values.items():
        text = text.replace(f'__{k}__', str(v))
    left = re.findall(r'__[A-Z_]+__', text)
    if left:
        die(f'template: unknown placeholders {sorted(set(left))}')
    return text


def submit(sw, runs, binary, dry_run):
    todo = pending_dirs(sw, runs)
    if not todo:
        print('nothing to submit: every run is done, queued or running')
        return
    per = int(sw.slurm['runs_per_task'])
    max_array = int(sw.slurm['max_array'])
    chunk = per * max_array
    stamp = time.strftime('%Y%m%d-%H%M%S')
    template = Path(sw.slurm['template']).read_text()
    run_task = sw.out / 'bin' / 'run_task.sh'
    for k in range(0, len(todo), chunk):
        part = todo[k:k + chunk]
        b = sw.out / 'batches' / f'{stamp}-{k // chunk:02d}'
        (b / 'logs').mkdir(parents=True, exist_ok=True)
        (b / 'tasks.txt').write_text(''.join(f'{d}\n' for d in part))
        (b / 'runs_per_task').write_text(f'{per}\n')
        n = (len(part) + per - 1) // per
        array = f'0-{n - 1}' + (f"%{sw.slurm['max_running']}" if int(sw.slurm['max_running']) > 0 else '')
        script = fill(template, {
            'JOB_NAME': sw.slurm['job_name'], 'PARTITION': sw.slurm['partition'], 'TIME': sw.slurm['time'],
            'MEM_PER_CPU': sw.slurm['mem_per_cpu'], 'ARRAY': array, 'LOG_DIR': b / 'logs',
            'RUN_TASK': run_task, 'TASKS': b / 'tasks.txt', 'RUNS_PER_TASK': per, 'BINARY': binary})
        (b / 'submit.sh').write_text(script)
        if dry_run:
            print(f'{b}/submit.sh: {len(part)} runs in {n} array tasks (not submitted)')
            continue
        r = subprocess.run(['sbatch', '--parsable', str(b / 'submit.sh')], capture_output=True, text=True)
        if r.returncode != 0:
            die(f'sbatch failed for {b}:\n{r.stderr.strip()}')
        job = r.stdout.strip().split(';')[0]
        (b / 'jobid').write_text(job + '\n')
        print(f'job {job}: {len(part)} runs in {n} array tasks ({b})')


def local(sw, runs, binary, jobs):
    todo = pending_dirs(sw, runs)
    if not todo:
        print('nothing to run: every run is done')
        return
    b = sw.out / 'batches' / f"{time.strftime('%Y%m%d-%H%M%S')}-local"
    b.mkdir(parents=True, exist_ok=True)
    (b / 'tasks.txt').write_text(''.join(f'{d}\n' for d in todo))
    run_task = sw.out / 'bin' / 'run_task.sh'
    print(f'running {len(todo)} runs on {jobs} processes')

    def one(i):
        return subprocess.run([str(run_task), str(b / 'tasks.txt'), str(i), '1', str(binary)]).returncode

    with ThreadPoolExecutor(jobs) as ex:
        bad = sum(1 for rc in ex.map(one, range(len(todo))) if rc != 0)
    print(f'{len(todo) - bad} done, {bad} failed')


# ------------------------------------------------------------------------------- aggregation
def collect(sw, runs, partial):
    galton = sw.out / 'bin' / sw.galton_stats.name
    if not galton.exists():
        die(f'{galton}: not found (run generate first)')
    cdir = sw.out / 'collect'
    cdir.mkdir(exist_ok=True)
    by = {}
    for r, s, _ in states(sw, runs):
        by.setdefault(r['cond'], []).append((r, s))
    for cond, lst in by.items():
        done = [r for r, s in lst if s == 'done']
        if len(done) < len(lst) and not partial:
            print(f'{cond}: {len(done)}/{len(lst)} runs done, skipped (--partial to aggregate anyway)')
            continue
        if not done:
            continue
        files = [str(r['dir'] / 'trajectories.dat') for r in done]
        out = cdir / f'{cond}.stats'
        listing = cdir / f'{cond}.runs'
        newest = max(os.path.getmtime(f) for f in files)
        if out.exists() and listing.exists() and (cdir / f'{cond}.arr').exists() and \
                listing.read_text().splitlines() == files and \
                os.path.getmtime(out) > newest:
            print(f'{cond}: up to date')
            continue
        r = subprocess.run([str(galton), *sw.collect_options, '--output', str(out),
                            '--per-arrangement', str(cdir / f'{cond}.arr'), *files],
                           capture_output=True, text=True)
        if r.returncode != 0:
            die(f'{cond}: galton_stats failed:\n{r.stderr.strip()}')
        listing.write_text(''.join(f + '\n' for f in files))
        print(f'{cond}: {len(done)} runs, {len({r["sha"] for r in done})} arrangements -> {out}')


# ------------------------------------------------------------------------------- packing
RUN_FILES = ('params.in', 'params.sha256', 'log.out', 'done', 'failed', 'started', 'stdout.txt', 'stderr.txt')


def pack(sw, runs, light, dest):
    """Compress what the analysis needs into one .tar.xz next to OUT (or DEST): the sweep file, the
    manifest, the current status table, collect/, the batches (submit scripts, task lists, SLURM
    logs) and, per run, its parameters, log, stamps, traps.dat and state.dat when present, and (unless light)
    trajectories.dat. The frozen
    executables stay behind: every output records the git hash that built it."""
    if not shutil.which('tar'):
        die('tar not found')
    out = sw.out
    table = status_text(sw, runs)
    broken = [f"{s:9s} {r['name']}  {why}" for r, s, why in states(sw, runs) if s in ('failed', 'truncated')]
    (out / 'status.txt').write_text(table + ''.join(b + '\n' for b in broken))
    names = ['sweep.toml', 'manifest.dat', 'status.txt']
    for sub in ('collect', 'batches'):
        if (out / sub).exists():
            names += [str(p.relative_to(out)) for p in sorted((out / sub).rglob('*')) if p.is_file()]
    n_traj = 0
    for r in runs:
        d = r['dir']
        names += [str((d / f).relative_to(out)) for f in RUN_FILES if (d / f).exists()]
        t = d / 'trajectories.dat'
        if not light and t.exists():
            names.append(str(t.relative_to(out)))
            n_traj += 1
        for extra in ('collisions.dat',):
            if not light and (d / extra).exists():
                names.append(str((d / extra).relative_to(out)))
        for small in ('traps.dat', 'state.dat'):   # trap visits (T2) and final state (B1): kept in light packs too
            if (d / small).exists():
                names.append(str((d / small).relative_to(out)))
    dest = Path(dest) if dest else out.parent / f"{out.name}-results-{time.strftime('%Y%m%d-%H%M')}.tar.xz"
    listing = out / '.pack_list'
    listing.write_text(''.join(f'{out.name}/{n}\n' for n in names))
    env = dict(os.environ, XZ_OPT=os.environ.get('XZ_OPT', '-6 -T0'))
    r = subprocess.run(['tar', '-cJf', str(dest), '-C', str(out.parent), '--files-from', str(listing)],
                       env=env, capture_output=True, text=True)
    listing.unlink()
    if r.returncode != 0:
        die(f'tar failed:\n{r.stderr.strip()}')
    size = dest.stat().st_size / 2**20
    print(f'{dest}: {len(names)} files, {n_traj} trajectory files, {size:.1f} MiB')
    print(f'unpack with: tar -xJf {dest.name}   (galton_stats reads the trajectories directly)')


# ------------------------------------------------------------------------------- cost
def cost(sw, runs):
    """Compute used by the done runs, for a ledger of the batch: runs, trajectories (grains that
    left or were trapped, from log.out) and core-hours (wall seconds of each single-threaded run,
    from its stamp), plus the hosts."""
    n = traj = 0
    sec = 0.0
    hosts = {}
    for r, s, _ in states(sw, runs):
        if s != 'done':
            continue
        d = r['dir']
        lines = (d / 'done').read_text().splitlines()
        n += 1
        sec += float(lines[3]) if len(lines) > 3 else 0.0
        if len(lines) > 2:
            h = lines[2].split('.')[0]
            hosts[h] = hosts.get(h, 0) + 1
        done = [l for l in (d / 'log.out').read_text().splitlines() if l.startswith('# done:')]
        m = re.search(r'exited (\d+), trapped (\d+)', done[-1]) if done else None
        traj += int(m.group(1)) + int(m.group(2)) if m else 0
    print(f'runs done: {n} of {len(runs)}\ntrajectories: {traj}\ncore-hours: {sec / 3600:.2f}\n'
          f'hosts: {", ".join(f"{h} ({c})" for h, c in sorted(hosts.items()))}')
    print('ledger row (tab-separated: date, segment, item, kind, machine, runs, trajectories, core-hours, source, note; fill the capitals):')
    print(f'DATE\tSEGMENT\t{sw.out.name}\tsimulation\tMACHINE\t{n}\t{traj}\t{sec / 3600:.2f}\tSOURCE\t'
          'launch.py cost')


# ------------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('sweep', help='sweep file (TOML)')
    ap.add_argument('command', choices=('generate', 'submit', 'local', 'status', 'collect', 'pack', 'cost'))
    ap.add_argument('-j', '--jobs', type=int, default=os.cpu_count(), help='processes (local, checks)')
    ap.add_argument('--dry-run', action='store_true', help='submit: write the batches, do not sbatch')
    ap.add_argument('--update-binary', action='store_true', help='replace the frozen executables')
    ap.add_argument('--list', choices=STATES, help='status: also list the runs in this state')
    ap.add_argument('--partial', action='store_true', help='collect: also incomplete conditions')
    ap.add_argument('--light', action='store_true', help='pack: leave the trajectory files out')
    ap.add_argument('--to', help='pack: archive path (default: OUT-results-DATE.tar.xz next to OUT)')
    a = ap.parse_args()
    sw = Sweep(a.sweep)
    if a.command in ('status', 'collect', 'pack', 'cost') and (sw.out / 'bin').exists():
        binary = sw.out / 'bin' / sw.binary.name
        runs = plan_runs(sw, binary, a.jobs)
    else:
        runs, binary = generate(sw, a.update_binary, a.jobs)
    if a.command == 'submit':
        submit(sw, runs, binary, a.dry_run)
    elif a.command == 'local':
        local(sw, runs, binary, a.jobs)
    elif a.command == 'status':
        status(sw, runs, a.list)
    elif a.command == 'collect':
        collect(sw, runs, a.partial)
    elif a.command == 'pack':
        pack(sw, runs, a.light, a.to)
    elif a.command == 'cost':
        cost(sw, runs)


if __name__ == '__main__':
    main()
