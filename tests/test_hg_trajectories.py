"""scripts/hg_trajectories.py reads a text trajectory file and its columnar copy (written by
test_trajectory_io) into the same columns, the columnar ones rounded to float32, and rejects a
columnar file whose body was altered.

    python3 tests/test_hg_trajectories.py TEXT_FILE COLUMNAR_FILE
"""
import sys
import tempfile
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'scripts'))
from hg_trajectories import read_trajectories  # noqa: E402


def main():
    th, tc = read_trajectories(sys.argv[1])
    ch, cc = read_trajectories(sys.argv[2])
    fails = 0
    if th != ch:
        print('headers differ'); fails += 1
    if list(tc) != list(cc):
        print('column names differ'); fails += 1
    for name, a in tc.items():
        b = cc[name]
        want = a if a.dtype != np.float64 else a.astype(np.float32).astype(np.float64)
        if a.dtype != b.dtype or not np.array_equal(want, b, equal_nan=a.dtype == np.float64):
            print(f'column {name} differs'); fails += 1
    raw = bytearray(Path(sys.argv[2]).read_bytes())
    raw[-1] ^= 1
    with tempfile.NamedTemporaryFile(suffix='.col', delete=False) as f:
        f.write(raw)
    try:
        read_trajectories(f.name)
        print('altered body accepted'); fails += 1
    except ValueError as e:
        if 'body_sha256' not in str(e):
            print(f'unexpected error: {e}'); fails += 1
    Path(f.name).unlink()
    n = len(tc['id'])
    print(f'hg_trajectories: {n} rows, {len(tc)} columns' + (', all checks passed' if not fails else f', {fails} failure(s)'))
    return 1 if fails else 0


if __name__ == '__main__':
    raise SystemExit(main())
