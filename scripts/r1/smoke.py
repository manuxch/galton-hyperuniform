#!/usr/bin/env python3
"""Timing probes of stage R1: replay archived runs on this machine and compare wall time and outcome.

    smoke.py --archived RUN_DIR [RUN_DIR ...] --arrays ARRAYS_DIR [ARRAYS_DIR ...] --out DIR [-j N] [--output FILE]

RUN_DIR: archived run directories (params.in, trajectories.dat, log.out) of any sweep. Each is run again here with its own
parameters (the obstacle file is found by the obstacle_sha256_body of its trajectory header among the .obs files of
ARRAYS_DIR; output goes to DIR/<name>/) with N runs at once, and the table gives for every run the contact pair, the wall
time and the outcome here, and the wall time and number of trapped grains of the archived run. A run with the same
seed and binary gives the same trapped count; the wall times depend on the machine and the load (N parallel runs), so this
table is a measurement of this machine and is not reproduced byte for byte. The last line is the mean ratio of the archived
to the local time, the factor between the cluster and this machine used to scale the cost of a sweep.
Default output: standard output.
"""
import argparse
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
from hgpaths import BIN  # noqa: E402


def read_keys(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith('#') or ':' not in line:
            continue
        k, _, v = line.partition(':')
        out[k.strip()] = v.strip()
    return out


def header_value(path, key):
    with open(path, 'rb') as f:        # the body of a columnar trajectory file is binary
        for raw in f:
            if not raw.startswith(b'#'):
                break
            line = raw.decode(errors='replace')
            if line.startswith(f'# {key}:'):
                return line.split(':', 1)[1].strip()
    return None


def index_arrays(dirs):
    idx = {}
    for d in dirs:
        for f in Path(d).rglob('*.obs'):
            sha = header_value(f, 'sha256_body')
            if sha:
                idx[sha] = f
    return idx


def done_line(log):
    m = None
    for line in Path(log).read_text().splitlines():
        if line.startswith('# done:'):
            m = line
    if not m:
        raise SystemExit(f'{log}: no "# done:" line (run not finished)')
    f = re.search(r'exited (\d+), trapped (\d+).*wall time ([\d.]+) s', m)
    return int(f[1]), int(f[2]), float(f[3])


def replay(src, arrays, out, binary):
    sha = header_value(src / 'trajectories.dat', 'obstacle_sha256_body')
    if sha not in arrays:
        raise SystemExit(f'{src}: obstacle file with sha256_body {sha} not found in the arrays')
    dst = out / src.name
    dst.mkdir(parents=True, exist_ok=True)
    text = []
    for line in (src / 'params.in').read_text().splitlines():
        key = line.split(':', 1)[0].strip()
        if key == 'obstacle_file':
            line = f'obstacle_file: {arrays[sha].resolve()}'
        elif key == 'output_dir':
            line = f'output_dir: {dst.resolve()}'
        text.append(line)
    (dst / 'params.in').write_text('\n'.join(text) + '\n')
    subprocess.run([str(binary), 'params.in'], cwd=dst, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return dst


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--archived', nargs='+', required=True, type=Path)
    ap.add_argument('--arrays', nargs='+', required=True)
    ap.add_argument('--out', required=True, type=Path)
    ap.add_argument('-j', type=int, default=4)
    ap.add_argument('--binary', type=Path, default=BIN / 'hyperGalton2D')
    ap.add_argument('--output', type=Path)
    a = ap.parse_args()
    arrays = index_arrays(a.arrays)
    with ThreadPoolExecutor(a.j) as ex:
        dsts = list(ex.map(lambda s: replay(s, arrays, a.out, a.binary), a.archived))
    lines = [f'# R1 timing probes, replay of {len(dsts)} archived runs with {a.j} runs at once on this machine; not part of the tests.',
             '# columns: run pair wall_s_local outcome | archived: wall_s trapped']
    ratios = []
    for src, dst in zip(a.archived, dsts):
        p = read_keys(src / 'params.in')
        ex_l, tr_l, w_l = done_line(dst / 'log.out')
        ex_a, tr_a, w_a = done_line(src / 'log.out')
        ratios.append(w_a / w_l)
        lines.append(f'{src.name} e{float(p["restitution_obstacle"]):g}mu{float(p["friction_obstacle"]):g} {w_l:.1f} '
                     f'exited {ex_l} trapped {tr_l} | archived {w_a:.1f} s, trapped {tr_a}')
    lines.append(f'# mean archived / local time: {sum(ratios) / len(ratios):.1f}')
    text = '\n'.join(lines) + '\n'
    if a.output:
        a.output.write_text(text)
    else:
        sys.stdout.write(text)


if __name__ == '__main__':
    main()
