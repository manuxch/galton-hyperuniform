#!/usr/bin/env python3
"""Check the numbers printed in paper 1 against the data tables of this repository.

    check_claims.py [--claims data/claims.tsv] [--data data] [--verbose] [--only SUBSTRING]

data/claims.tsv lists, one per row, the numbers printed in the paper and its supplement: where each one appears (file, line,
section of the manuscript), the value as printed, how it is obtained and the script that produces the table it is read from.
Lines that start with '#' are comments (the first ones record the manuscript version the line numbers refer to). Columns
(tab-separated):

  id        running number
  paper     main (draft.tex and the sec*.tex it inputs) or supplement
  file      manuscript file in which the number is printed
  line      line of that file in the manuscript version recorded in the header of claims.tsv
  section   section of the manuscript (II.B, S6, abstract, ...) and, for a table or a figure caption, its number
  printed   the number as printed, with its sign and decimals (a percentage as the number of percent; 'x10^5' forms as 5.7e5)
  kind      data      read from a table of data/ (the columns below), then checked
            param     a parameter of the design (box size, density, number of grains, seed, threshold, ...), not data
            count     a count that follows from the design (arrangements, runs) or from the construction of a table
            bound     a bound printed as a number ("within 0.5 %"): passes if the table value is not larger than the printed one
            literature  a value taken from another publication
            derived   a value that is computed from other printed numbers (for example a ratio of two quoted effects)
            disagrees the table does not give the printed number although it is the cell the number is taken from: a finding for the
                      author, reported on every run (it fails only with --strict; if the table starts to agree, the row is an error:
                      change its kind)
            untraced  no table of this repository gives it: reported by this script as a finding
  data_file, row, column   the cell a = (file under data/, a regular expression that selects the first line containing it (a pattern that starts with '#' searches the comment lines),
            the column). The column is an integer (0-based, fields split on blanks, or on '|' for tables that use it), or
            a name from the '# columns:' line of the file, or 're:PATTERN', whose first group is the number. 'name#k' picks the k-th number of a field such as 0.88[0.01].
            '@n' after the row expression selects the n-th matching line (1-based). A column 'sum:C', 'mean:C', 'sd:C', 'sem:C', 'min:C',
            'max:C' or 'n:C' aggregates the column over every matching line (sd with n-1).
  extra     further cells b=..., c=... as file::row::column, separated by ';;'
  expr      python expression of a, b, c (and math functions) that gives the printed quantity; default a
  script    the script that writes the data file (for the record)
  note      free text

A value passes if it equals the printed one to the last printed digit (|value - printed| <= half a unit of the last digit);
'near' is a difference of up to one unit (a rounding or an input that differs slightly), anything larger is a mismatch.
A row with a data_file is read and compared whatever its kind (a parameter or a count that a table also holds is checked
too); a row without one is only counted ('not-in-data'), except 'untraced', which is listed. Exit status 1 if there are
mismatches or errors or, with --strict, untraced claims.
"""
import argparse
import csv
import math
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts'))
from hgpaths import DATA  # noqa: E402

NUM = re.compile(r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?')


def parse_printed(s):
    """(value, decimals) of a printed number: '-0.151', '44', '5.7e5', '0.0044'."""
    s = s.strip().replace('−', '-')
    m = NUM.fullmatch(s)
    if not m:
        raise ValueError(f'cannot read printed value {s!r}')
    mant = re.split('[eE]', s)[0]
    dec = len(mant.split('.')[1]) if '.' in mant else 0
    exp = int(re.split('[eE]', s)[1]) if re.search('[eE]', s) else 0
    return float(s), dec - exp


class Tables:
    def __init__(self, data):
        self.data = Path(data)
        self.cache = {}

    def lines(self, name):
        if name not in self.cache:
            rows, cols, comments = [], None, []
            for line in (self.data / name).read_text().splitlines():
                if line.startswith('#'):
                    comments.append(line)
                    if line.startswith('# columns:'):
                        cols = line.split(':', 1)[1].split()
                    continue
                if line.strip():
                    rows.append(line)
            self.cache[name] = (rows, cols, comments)
        return self.cache[name]

    def cell(self, name, row, col):
        rows, cols, comments = self.lines(name)
        n = 1
        m = re.fullmatch(r'(.*)@(\d+)', row)
        if m:
            row, n = m[1], int(m[2])
        hits = [r for r in (comments if row.startswith('#') else rows) if re.search(row, r)]
        agg = None
        m = re.match(r'(sum|mean|sd|sem|n|min|max):(.*)', col)
        if m:                                    # aggregate over every line that matches
            agg, col = m[1], m[2]
        elif len(hits) < n:
            raise KeyError(f'{name}: no line {n} matching {row!r}')
        if not hits:
            raise KeyError(f'{name}: no line matching {row!r}')
        k = 0
        m = re.fullmatch(r'(.*)#(\d+)', col)
        if m:
            col, k = m[1], int(m[2])

        def one(line):
            if col.startswith('re:'):          # first group of a regular expression applied to the line
                m = re.search(col[3:], line)
                if not m:
                    raise KeyError(f'{name}: {col!r} does not match {line[:60]!r}')
                return float(m[1])
            fields = [f.strip() for f in line.split('|')] if '|' in line else line.split('\t') if '\t' in line else line.split()
            if col.lstrip('-').isdigit():
                idx = int(col)
            else:
                if not cols or col not in cols:
                    raise KeyError(f'{name}: no column {col!r}')
                idx = cols.index(col)
            return float(NUM.findall(fields[idx])[k])
        if agg is None:
            return one(hits[n - 1])
        v = [one(h) for h in hits]
        if agg == 'n':
            return float(len(v))
        mean = sum(v) / len(v)
        sd = math.sqrt(sum((x - mean) ** 2 for x in v) / (len(v) - 1)) if len(v) > 1 else 0.0
        return {'sum': sum(v), 'mean': mean, 'sd': sd, 'sem': sd / math.sqrt(len(v)), 'min': min(v), 'max': max(v)}[agg]


def evaluate(tables, claim):
    env = {k: getattr(math, k) for k in dir(math) if not k.startswith('_')}
    env.update({k: v for k, v in (('abs', abs), ('max', max), ('min', min), ('round', round), ('sum', sum), ('len', len))})
    env['a'] = tables.cell(claim['data_file'], claim['row'], claim['column'])
    for part in filter(None, (p.strip() for p in claim['extra'].split(';;'))):
        name, _, ref = part.partition('=')
        f, r, c = ref.split('::')
        env[name.strip()] = tables.cell(f, r, c)
    return float(eval(claim['expr'] or 'a', {'__builtins__': {}}, env))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--claims', type=Path, default=DATA / 'claims.tsv')
    ap.add_argument('--data', type=Path, default=DATA)
    ap.add_argument('--verbose', action='store_true', help='list every claim, not only the exceptions')
    ap.add_argument('--only', default='', help='only claims whose paper/section/note contain this text')
    ap.add_argument('--strict', action='store_true', help='untraced claims also give exit status 1')
    a = ap.parse_args()
    tables = Tables(a.data)
    with open(a.claims, newline='') as f:
        claims = list(csv.DictReader((l for l in f if not l.startswith('#')), delimiter='\t'))
    count = {}
    by_kind = {}
    bad = []
    for c in claims:
        if a.only and a.only not in '\t'.join((c['paper'], c['file'], c['line'], c['section'], c['note'])):
            continue
        where = f'{c["file"]}:{c["line"]} ({c["section"]})'
        by_kind[c['kind']] = by_kind.get(c['kind'], 0) + 1
        if not c['data_file']:                   # nothing to read: only listed
            status = 'untraced' if c['kind'] == 'untraced' else 'not-in-data'
            count[status] = count.get(status, 0) + 1
            if status == 'untraced':
                bad.append(f'UNTRACED  {where}: {c["printed"]}  {c["note"]}')
            elif a.verbose:
                print(f'{c["kind"]:10}{where}: {c["printed"]}  {c["note"]}')
            continue
        try:
            value = evaluate(tables, c)
            printed, dec = parse_printed(c['printed'])
        except (KeyError, ValueError, IndexError, FileNotFoundError, ZeroDivisionError, NameError, TypeError) as e:
            count['error'] = count.get('error', 0) + 1
            bad.append(f'ERROR     {where}: {c["printed"]}: {e!r}')
            continue
        unit = 10.0 ** -dec
        diff = abs(value - printed) / unit
        status = 'pass' if diff <= 0.5 + 1e-6 else 'near' if diff <= 1.0 + 1e-6 else 'mismatch'
        if c['kind'] == 'bound' or (c['kind'] == 'disagrees' and c['expr'] and 'bound' in c['note']):
            status = 'pass' if value <= printed + 1e-12 else 'mismatch'
        if c['kind'] == 'disagrees':
            if status == 'pass':
                status = 'resolved'
                bad.append(f'RESOLVED  {where}: {c["printed"]} now agrees with the table: change the kind of the row')
            else:
                status = 'disagrees'
        count[status] = count.get(status, 0) + 1
        if status in ('near', 'mismatch'):
            bad.append(f'{status.upper():9} {where}: printed {c["printed"]}, table gives {value:.6g} '
                       f'({c["data_file"]} [{c["row"]}] {c["column"]}){" " + c["note"] if c["note"] else ""}')
        elif a.verbose:
            print(f'pass      {where}: {c["printed"]}  = {value:.6g}')
    for b in bad:
        print(b)
    print('claims by kind: ' + ', '.join(f'{k} {v}' for k, v in sorted(by_kind.items())))
    print('claims checked: ' + ', '.join(f'{k} {v}' for k, v in sorted(count.items())) + f'; total {sum(count.values())}')
    sys.exit(1 if count.get('mismatch') or count.get('error') or count.get('resolved') or (a.strict and (count.get('untraced') or count.get('disagrees'))) else 0)


if __name__ == '__main__':
    main()
