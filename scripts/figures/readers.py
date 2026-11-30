"""Readers of the result tables that the paper figures draw (no plotting here).

Every function takes the path of a table under data/ (see scripts/hgpaths.py) and returns plain
Python or NumPy objects. The tables are written by the analysis scripts of each stage.
"""
import re
from pathlib import Path

import numpy as np

# Display order of the dense-flow classes, from the fluid towards the stealthy, then the controls with the
# hyperuniformity removed.
CLASS_ORDER = ('bhi', 'thi', 'fluid', 'sep', 'blo', 'tlo', 'tnr', 'stealthy', 'lr20', 'lr5', 'lr2.5')

# Lateral-displacement histogram of the size-separation runs: 1-unit bins from -90 to 90.
EDGES = np.arange(-90.0, 90.0001, 1.0)


def read_obstacles(path):
    """Obstacle file: (header dict, N x 2 array of centres)."""
    head, xy = {}, []
    for line in open(path):
        if line.startswith('# ') and ':' in line:
            k, v = line[2:].split(':', 1)
            head[k.strip()] = v.strip()
        elif not line.startswith('#'):
            xy.append(line.split()[:2])
    return head, np.array(xy, float)


def read_structure(path):
    """Per family, mean and sd over arrangements of the two order coordinates (data/t1/structure_rho*.txt)."""
    out = {}
    for line in open(path):
        if line.startswith('#'):
            continue
        f = line.split()
        out[f[0]] = np.array([float(x) for x in f[2:]])
    return out


def read_families(path):
    """Family means of the observables (data/t1/families.dat): {(rho, family): {column: (value, standard error)}}."""
    hdr = [l for l in open(path) if l.startswith('# columns')][0].split(':')[1].split()
    t = {}
    for line in open(path):
        if line.startswith('#'):
            continue
        f = line.split()
        t[(f[0], f[1])] = {h: (float(f[i]), float(f[i + 1]) if i + 1 < len(f) and hdr[i + 1] == 'se' else 0.0)
                           for i, h in enumerate(hdr) if i >= 2 and h != 'se'}
    return t


def read_gamma(path):
    """Width series (data/lx_series/gamma.txt): ({(observable, class): rows per width}, {(observable, class): gamma triple})."""
    width, gamma = {}, {}
    for line in open(path):
        if line.startswith('#'):
            continue
        f = line.split()
        if f[1] == 'difference':
            gamma[(f[0], 'diff')] = tuple(map(float, f[2:5]))
        elif f[2] == 'gamma':
            gamma[(f[0], f[1])] = tuple(map(float, f[3:6]))
        else:
            width.setdefault((f[0], f[1]), []).append([float(x) for x in f[2:]])
    return {k: np.array(v) for k, v in width.items()}, gamma


def read_table(path):
    """Rows of a '|'-separated table as lists of strings (comment lines skipped)."""
    rows = []
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        rows.append(line.replace('|', ' ').split())
    return rows


def ratio_line(path, key):
    """The first 'value [lo, hi]' that follows `key` in a line of the file."""
    for line in open(path):
        if key in line:
            m = re.search(r'([\d.]+) \[([\d.]+), ([\d.]+)\]', line.split(key, 1)[1])
            return tuple(float(x) for x in m.groups())
    raise KeyError(key)


def read_exit_hist(path):
    """Histograms of the lateral displacement of the exiting grains (data/s1/exit_hist.dat): {(class, size): counts}."""
    out = {}
    for line in open(path):
        if line.startswith('#'):
            continue
        f = line.split()
        out[(f[0], float(f[1]))] = np.array([int(c) for c in f[4:]], float)
    return out


def density(h):
    """Counts of a histogram on EDGES as a probability density."""
    return h / (h.sum() * (EDGES[1] - EDGES[0]))


def read_dense_rows(path):
    """One row per run of the dense-flow table (data/dense_flow/arrangements.dat), as lists of strings."""
    return [l.split() for l in open(path) if not l.startswith('#')]


def mean_ci(values):
    """Mean and half-width of the 95 % Student-t interval."""
    from scipy import stats
    v = np.asarray(values, float)
    return v.mean(), stats.t.ppf(0.975, len(v) - 1) * v.std(ddof=1) / np.sqrt(len(v))


def read_potential(path):
    """Pair-potential table of the matched fluid: (header dict, array of lower bin edge, u/kT, g_ref)."""
    h = {}
    for line in open(path):
        if line.startswith('# ') and ':' in line:
            k, v = line[2:].split(':', 1)
            h[k.strip()] = v.strip()
    return h, np.loadtxt(path)


def read_effects(path):
    """Summary table of relative effects (data/summary/effects.txt, written by scripts/tables/make_effects.py).

    Rows: regime, name, effect (%), lower and upper end of the 95 % interval (%), arrangements per class, source.
    """
    rows = []
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        f = [x.strip() for x in line.split('|')]
        rows.append(dict(regime=f[0], name=f[1], m=float(f[2]), lo=float(f[3]), hi=float(f[4]), n=f[5], source=f[6]))
    return rows


def rows_of(path):
    """Whitespace-separated data lines of a text table, as lists of strings."""
    return [l.split() for l in Path(path).read_text().splitlines() if l.strip() and not l.startswith('#')]
