"""Reader of hyperGalton2D trajectory files, text or columnar (see src/trajectory_io.hpp).

    from hg_trajectories import read_trajectories
    header, cols = read_trajectories('runs/x/trajectories.dat')
    cols['dx_at_10'], cols['t_exit'], ...   # numpy arrays, one value per grain

header holds the "# key: value" lines (provenance and totals) as strings; cols maps every column
name of the "# columns:" line to an array (int for id and hits, bool for trapped, float otherwise;
NaN where a grain has no value). For a columnar file the body size and its SHA-256 are verified,
and the row count against n_grains. The C++ reader (trajectory_io) is the strict one; this is for
the figure and analysis scripts.
"""
import hashlib
from pathlib import Path

import numpy as np

MAGIC = b'# trajectory_format: columnar 1'
_DTYPES = {'i4': '<i4', 'u1': 'u1', 'f4': '<f4'}
_FORMAT_KEYS = {'trajectory_format', 'types', 'rows', 'body_bytes', 'body_sha256'}


def _header_line(line, header, extra):
    body = line[1:].strip()
    if ':' not in body:
        return None
    key, _, value = body.partition(':')
    key, value = key.strip(), value.strip()
    if key == 'columns':
        return value.split()
    (extra if key in _FORMAT_KEYS else header)[key] = value
    return None


def read_trajectories(path):
    """Returns (header, columns) of a trajectory file of either format."""
    path = Path(path)
    raw = path.read_bytes()
    header, extra, names = {}, {}, None
    if raw.startswith(MAGIC):
        end = raw.find(b'\n# end_header\n')
        if end < 0:
            raise ValueError(f'{path}: no "# end_header" line')
        for line in raw[:end].decode().splitlines():
            names = _header_line(line, header, extra) or names
        body = raw[end + len(b'\n# end_header\n'):]
        types = extra['types'].split()
        n = int(extra['rows'])
        if len(types) != len(names):
            raise ValueError(f'{path}: {len(types)} types for {len(names)} columns')
        need = n * sum(np.dtype(_DTYPES[t]).itemsize for t in types)
        if len(body) != int(extra['body_bytes']) or len(body) != need:
            raise ValueError(f'{path}: body has {len(body)} bytes, header declares {extra["body_bytes"]}, columns need {need}')
        if hashlib.sha256(body).hexdigest() != extra['body_sha256']:
            raise ValueError(f'{path}: body_sha256 does not match the body')
        cols, off = {}, 0
        for name, t in zip(names, types):
            a = np.frombuffer(body, dtype=_DTYPES[t], count=n, offset=off)
            off += a.nbytes
            cols[name] = a.astype(bool) if t == 'u1' else a.astype(np.int64) if t == 'i4' else a.astype(np.float64)
    else:
        rows = []
        for line in raw.decode().splitlines():
            if line.startswith('#'):
                names = _header_line(line, header, extra) or names
            elif line.strip():
                rows.append(line.split())
        if names is None:
            raise ValueError(f'{path}: no "# columns:" line')
        a = np.array(rows, dtype=float).reshape(len(rows), len(names))
        cols = {}
        for i, name in enumerate(names):
            v = a[:, i]
            cols[name] = v.astype(bool) if name == 'trapped' else v.astype(np.int64) if name in ('id', 'hits') else v
        n = len(rows)
    if 'n_grains' in header and int(header['n_grains']) != n:
        raise ValueError(f'{path}: {n} rows, but n_grains is {header["n_grains"]}')
    return header, cols


def species_of(fractions, ids):
    """Species index of each grain id for the shares `fractions` (the rule of src/species.hpp: the first species
    whose cumulative share exceeds u = frac((id + 1/2) phi), phi the golden ratio conjugate)."""
    f = np.asarray(fractions, float)
    cum = np.cumsum(f / f.sum())
    ids = np.asarray(ids)
    u = (ids + 0.5) * 0.6180339887498949
    u -= np.floor(u)
    return np.minimum(np.searchsorted(cum, u, side='right'), len(f) - 1)
