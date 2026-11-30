#!/usr/bin/env python3
"""Self-contained bundle of a sweep, to copy to a cluster that has no clone of the repository.

    bundle.py SWEEP.toml DEST_DIR [--name NAME] [--output PATH] [--allow-dynamic]

Writes DEST_DIR/NAME/ and DEST_DIR/NAME.tar.gz (NAME: the sweep file's stem) with

    NAME/sweep.toml            the sweep, with every path rewritten relative to the bundle
    NAME/bin/                  hyperGalton2D and galton_stats (must be static unless --allow-dynamic)
    NAME/scripts/launch.py     the launcher (with hgpaths.py), and scripts/slurm/{submit.tpl,run_task.sh}
    NAME/params/base.in        the base parameter file
    NAME/obstacles/*.obs       every obstacle file of [arrays] (sha256-checked copies; one
                               subdirectory seeds<N>/ per seed count when they differ)
    NAME/README.txt            the commands to run on the cluster

On the cluster: tar -xzf NAME.tar.gz && cd NAME && python3 scripts/launch.py sweep.toml submit.
--output sets the run directory of the bundled sweep (default runs/NAME, inside the bundle);
give an absolute scratch path when the bundle lives in a small home directory.
"""
import argparse
import hashlib
import shutil
import subprocess
import sys
import tarfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import launch  # noqa: E402  (Sweep: the same parsing and path rules as the launcher)


def toml_value(v):
    if isinstance(v, bool):
        return 'true' if v else 'false'
    if isinstance(v, (int, float)):
        return repr(v)
    if isinstance(v, str):
        return '"' + v.replace('\\', '\\\\').replace('"', '\\"') + '"'
    if isinstance(v, list):
        return '[' + ', '.join(toml_value(x) for x in v) + ']'
    if isinstance(v, dict):
        return '{' + ', '.join(f'{k} = {toml_value(x)}' for k, x in v.items()) + '}'
    raise SystemExit(f'bundle.py: cannot write {v!r} as TOML')


def table(name, d):
    if not d:
        return ''
    return f'\n[{name}]\n' + ''.join(f'{k} = {toml_value(v)}\n' for k, v in d.items())


def is_static(path):
    r = subprocess.run(['ldd', str(path)], capture_output=True, text=True)
    return '=>' not in r.stdout


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('sweep')
    ap.add_argument('dest')
    ap.add_argument('--name')
    ap.add_argument('--output', help='run directory of the bundled sweep (default runs/NAME)')
    ap.add_argument('--allow-dynamic', action='store_true', help='accept dynamically linked executables')
    a = ap.parse_args()
    sw = launch.Sweep(a.sweep)
    name = a.name or Path(a.sweep).stem
    root = Path(a.dest).resolve() / name
    if root.exists():
        sys.exit(f'bundle.py: {root} exists; remove it or choose another --name')

    for exe in (sw.binary, sw.galton_stats):
        if not exe.exists():
            sys.exit(f'bundle.py: {exe} not found')
        if not is_static(exe) and not a.allow_dynamic:
            sys.exit(f'bundle.py: {exe} is dynamically linked; build with -DHYPERGALTON_STATIC=ON '
                     '-DHYPERGALTON_NATIVE=OFF (or pass --allow-dynamic)')
    (root / 'bin').mkdir(parents=True)
    (root / 'scripts' / 'slurm').mkdir(parents=True)
    (root / 'params').mkdir()
    (root / 'obstacles').mkdir()
    shutil.copy2(sw.binary, root / 'bin' / 'hyperGalton2D')
    shutil.copy2(sw.galton_stats, root / 'bin' / 'galton_stats')
    shutil.copy2(HERE / 'launch.py', root / 'scripts' / 'launch.py')
    shutil.copy2(HERE / 'hgpaths.py', root / 'scripts' / 'hgpaths.py')
    shutil.copy2(HERE / 'slurm' / 'run_task.sh', root / 'scripts' / 'slurm' / 'run_task.sh')
    shutil.copy2(sw.slurm['template'], root / 'scripts' / 'slurm' / 'submit.tpl')
    shutil.copy2(sw.base, root / 'params' / 'base.in')
    # One group (seed count, label): obstacles/*.obs; several: obstacles/seeds<N>[_<label>]/*.obs,
    # one files table each.
    keys = list(zip(sw.seeds, sw.labels))
    groups = sorted(set(keys))
    params = {}
    for k, prm in zip(keys, sw.params):
        if params.setdefault(k, prm) != prm:
            sys.exit(f'bundle.py: two tables with {k[0]} seeds and label "{k[1]}" set different params')
    plain = len(groups) == 1 and not groups[0][1]

    def sub(g):
        return Path('obstacles') if plain else Path('obstacles') / (f'seeds{g[0]}' + (f'_{g[1]}' if g[1] else ''))

    names = set()
    for f, n in zip(sw.files, keys):
        if (sub(n), f.name) in names:
            sys.exit(f'bundle.py: two obstacle files named {f.name}; rename one')
        names.add((sub(n), f.name))
        dst = root / sub(n) / f.name
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(f, dst)
        if sha(dst) != sha(f):
            sys.exit(f'bundle.py: copy of {f} differs')

    slurm = {k: v for k, v in sw.slurm.items() if k != 'template'}
    slurm['template'] = 'scripts/slurm/submit.tpl'
    if plain:
        arrays = {'files': ['obstacles/*.obs'], 'seeds_per_array': groups[0][0], 'seed_base': sw.seed_base}
    else:
        arrays = {'files': [{'glob': f'{sub(g)}/*.obs', 'seeds_per_array': g[0], **({'label': g[1]} if g[1] else {}),
                             **({'params': params[g]} if params[g] else {})}
                            for g in groups], 'seed_base': sw.seed_base}
    text = (f'# Bundled by scripts/bundle.py from {Path(a.sweep).name}\n'
            f'base = "params/base.in"\n'
            f'output = {toml_value(a.output or f"runs/{name}")}\n'
            f'binary = "bin/hyperGalton2D"\n'
            f'galton_stats = "bin/galton_stats"\n'
            + table('arrays', arrays) + table('fixed', sw.fixed) + table('sweep', sw.sweep)
            + table('slurm', slurm)
            + table('collect', {'options': sw.collect_options} if sw.collect_options else {}))
    (root / 'sweep.toml').write_text(text)
    seeds_text = ', '.join(f'{keys.count(g)} files x {g[0]} seeds' + (f' ({g[1]})' if g[1] else '') for g in groups)
    version = subprocess.run([str(root / 'bin' / 'hyperGalton2D'), '--version'], capture_output=True,
                             text=True).stdout.strip()
    (root / 'README.txt').write_text(f"""hyperGalton2D sweep bundle "{name}"
{version}
{len(set(sw.files))} obstacle files, {sum(sw.seeds)} runs per point of [sweep] ({seeds_text}).

On the cluster (Python >= 3.11):

  tar -xzf {name}.tar.gz && cd {name}
  python3 scripts/launch.py sweep.toml submit --dry-run   # writes the batches; check submit.sh
  python3 scripts/launch.py sweep.toml submit             # sbatch
  python3 scripts/launch.py sweep.toml status             # also: --list failed / truncated
  python3 scripts/launch.py sweep.toml collect            # galton_stats per condition
  python3 scripts/launch.py sweep.toml pack               # results -> one .tar.xz to copy home
  python3 scripts/launch.py sweep.toml pack --light       # the same without trajectories.dat

A second submit after a time limit or a failure runs only what is not done.
""")
    # Check the bundle the way the cluster will read it.
    launch.Sweep(root / 'sweep.toml')
    tgz = root.parent / f'{name}.tar.gz'
    with tarfile.open(tgz, 'w:gz') as t:
        t.add(root, arcname=name)
    print(f'{root}/ and {tgz} ({tgz.stat().st_size / 2**20:.1f} MiB): {len(sw.files)} obstacle files')


if __name__ == '__main__':
    main()
