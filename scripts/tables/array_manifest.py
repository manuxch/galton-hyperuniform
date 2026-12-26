#!/usr/bin/env python3
"""Manifest of the obstacle arrangements of the paper, and verification of regenerated arrangements against it.

    array_manifest.py make ARRAYS_DIR --stages pilot,lx_series,t1,... [--output data/manifests/arrays_sha256.tsv]
    array_manifest.py verify ARRAYS_DIR --stage STAGE [--manifest FILE] [--complete]
    array_manifest.py verify ARRAYS_DIR --any [--manifest FILE]

An obstacle file is a header of '#' lines and a body of 'x y' records; the header declares sha256_body, the SHA-256 of the body bytes
with no normalisation (the same rule as src/obstacles_io.cpp). The manifest has one line per file: stage, name of the file relative to
the directory of its stage, and the sha256_body.

make    reads the headers of ARRAYS_DIR/<stage>/**/*.obs (the files are only read), recomputes every body hash, refuses a file whose
        declared hash differs from its body, and writes the manifest.
verify  recomputes the body hash of every .obs under ARRAYS_DIR and compares it with the manifest: with --stage the entry of the same
        stage and relative name must have that hash; with --any it is enough that the hash is in the manifest. --complete also
        requires that every manifest entry of the stage is present. Exit status 1 on a bad header, a file not in the manifest or (with
        --complete) a missing file; 3 if the only differences are bodies that differ from the manifest (the minimisation of the stealthy patterns
        and the Monte Carlo of the fluids do not give the same digits on every processor).
"""
import argparse
import hashlib
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MANIFEST = ROOT / 'data/manifests/arrays_sha256.tsv'


def split_obs(path):
    """(declared sha256_body or None, recomputed sha256 of the body) of an obstacle file."""
    raw = Path(path).read_bytes()
    pos = 0
    declared = None
    while pos < len(raw) and raw[pos:pos + 1] == b'#':
        eol = raw.find(b'\n', pos)
        eol = len(raw) - 1 if eol < 0 else eol
        line = raw[pos:eol].decode()
        if line.startswith('# sha256_body:'):
            declared = line.split(':', 1)[1].strip()
        pos = eol + 1
    return declared, hashlib.sha256(raw[pos:]).hexdigest()


def read_manifest(path):
    entries = {}
    for line in Path(path).read_text().splitlines():
        if not line.strip() or line.startswith('#'):
            continue
        stage, name, sha = line.split('\t')
        entries[(stage, name)] = sha
    return entries


def make(a):
    out = []
    for stage in a.stages.split(','):
        base = Path(a.arrays) / stage
        files = sorted(p for p in base.rglob('*.obs'))
        if not files:
            sys.exit(f'no .obs file under {base}')
        for p in files:
            declared, body = split_obs(p)
            if declared != body:
                sys.exit(f'{p}: declared sha256_body {declared} differs from the body {body}')
            out.append((stage, p.relative_to(base).as_posix(), body))
    with open(a.output, 'w') as f:
        f.write('# sha256_body of every obstacle arrangement of the stages of the paper (scripts/tables/array_manifest.py make)\n')
        f.write('# columns: stage file sha256_body; file is relative to the directory of its stage; separator: tab\n')
        for row in out:
            f.write('\t'.join(row) + '\n')
    counts = {}
    for stage, _, _ in out:
        counts[stage] = counts.get(stage, 0) + 1
    print(f'{len(out)} arrangements written to {a.output}: ' + ', '.join(f'{k} {v}' for k, v in counts.items()))


def verify(a):
    man = read_manifest(a.manifest)
    by_hash = {}
    for (st, name), sha in man.items():
        by_hash.setdefault(sha, []).append((st, name))
    base = Path(a.arrays)
    files = sorted(base.rglob('*.obs'))
    if not files:
        sys.exit(f'no .obs file under {base}')
    bad = other = 0
    seen = set()
    for p in files:
        declared, body = split_obs(p)
        rel = p.relative_to(base).as_posix()
        if declared != body:
            print(f'BAD HEADER  {rel}: declared {declared}, body {body}')
            bad += 1
        elif a.any:
            if body not in by_hash:
                print(f'NOT LISTED  {rel}: {body}')
                bad += 1
        else:
            want = man.get((a.stage, rel))
            if want is None:
                print(f'NOT LISTED  {rel}: no entry {a.stage}/{rel}')
                bad += 1
            elif want != body:
                print(f'MISMATCH    {rel}: manifest {want}, regenerated {body}')
                other += 1
            seen.add(rel)
    missing = [n for (st, n) in man if st == a.stage and n not in seen] if (a.complete and not a.any) else []
    for n in missing:
        print(f'MISSING     {a.stage}/{n}')
    print(f'{len(files)} files checked, {bad + other} differ' + (f', {len(missing)} missing' if a.complete else ''))
    sys.exit(1 if bad or missing else 3 if other else 0)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    m = sub.add_parser('make')
    m.add_argument('arrays')
    m.add_argument('--stages', required=True)
    m.add_argument('--output', type=Path, default=MANIFEST)
    v = sub.add_parser('verify')
    v.add_argument('arrays')
    v.add_argument('--manifest', type=Path, default=MANIFEST)
    g = v.add_mutually_exclusive_group(required=True)
    g.add_argument('--stage')
    g.add_argument('--any', action='store_true')
    v.add_argument('--complete', action='store_true')
    a = ap.parse_args()
    make(a) if a.cmd == 'make' else verify(a)


if __name__ == '__main__':
    main()
