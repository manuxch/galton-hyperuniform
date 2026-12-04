#!/usr/bin/env python3
"""scripts/tables/check_claims.py: the table of printed numbers against the tables of data/.

    test_check_claims.py REPO_ROOT

1. Synthetic claims against a small table: a number that equals the cell passes, one that differs by one unit of its last digit is
   near, one that differs by more is a mismatch (exit status 1), an untraced claim is only listed (exit status 1 with --strict),
   and the selectors (column by name, 're:' and 'k' of a field, aggregates, 'extra' cells, expr, a bound) read the right cells.
2. data/claims.tsv of the repository: no mismatch and no error (non-strict: untraced and near claims are findings listed by the
   script, not failures), and every printed row has a kind.
"""
import subprocess
import sys
import tempfile
from pathlib import Path

root = Path(sys.argv[1]).resolve()
script = root / 'scripts/tables/check_claims.py'
failures = 0


def expect(cond, what):
    global failures
    print(('ok    ' if cond else 'FAIL  ') + what)
    failures += not cond


def run(claims, data, *args):
    return subprocess.run([sys.executable, str(script), '--claims', str(claims), '--data', str(data), *args], capture_output=True, text=True)


COLS = 'id\tpaper\tfile\tline\tsection\tprinted\tkind\tdata_file\trow\tcolumn\textra\texpr\tscript\tnote'


def claim(i, printed, kind='data', d='t.txt', row='', col='', extra='', expr=''):
    return '\t'.join([str(i), 'main', 'a.tex', str(i), 'II', printed, kind, d, row, str(col), extra, expr, '', ''])


with tempfile.TemporaryDirectory() as tmp:
    tmp = Path(tmp)
    (tmp / 't.txt').write_text('# a comment line: x = 7\n# columns: name u v w\nr1 1.234 0.50[0.05] 10\nr2 2.000 0.70[0.07] 30\n')
    rows = [claim(1, '1.23', row='^r1 ', col='u'),                   # pass
            claim(2, '1.24', row='^r1 ', col='u'),                   # near (one unit)
            claim(3, '1.30', row='^r1 ', col='u'),                   # mismatch
            claim(4, '0.5', row='^r1 ', col='v#0'),                  # k-th number of a field
            claim(5, '0.05', row='^r1 ', col='v#1'),
            claim(6, '7', row='# a comment', col='re:x = (\\d+)'),   # regular expression on a comment line
            claim(7, '40', row='^r', col='sum:w'),                   # aggregate
            claim(8, '20', row='^r', col='mean:w'),
            claim(9, '3', row='^r1 ', col='w', extra='b=t.txt::^r2 ::w', expr='b/a'),   # extra cell and expression
            claim(10, '1.3', kind='bound', row='^r1 ', col='u'),     # a bound: the table value 1.234 is below 1.3
            claim(11, '5', kind='param', d=''),                            # not in data
            claim(12, '9', kind='untraced', d='')]
    for name, sel in (('all', rows), ('no mismatch', rows[:2] + rows[3:])):
        (tmp / f'{name}.tsv').write_text('# header\n' + COLS + '\n' + '\n'.join(sel) + '\n')
    r = run(tmp / 'all.tsv', tmp)
    expect(r.returncode == 1 and 'MISMATCH' in r.stdout and 'printed 1.30' in r.stdout, 'a mismatch gives exit status 1 and is named')
    expect('NEAR' in r.stdout and 'printed 1.24' in r.stdout, 'a difference of one unit of the last digit is near')
    r = run(tmp / 'no mismatch.tsv', tmp)
    expect(r.returncode == 0 and 'mismatch' not in r.stdout.lower().replace('no mismatch', ''), 'near claims, parameters and untraced claims alone do not fail')
    expect('UNTRACED' in r.stdout, 'an untraced claim is listed')
    expect('pass 8' in r.stdout.split('claims checked:')[1], 'the other claims pass (selectors read the right cells): ' + r.stdout.strip().splitlines()[-1])
    r = run(tmp / 'no mismatch.tsv', tmp, '--strict')
    expect(r.returncode == 1, '--strict makes an untraced claim fail')

r = subprocess.run([sys.executable, str(script)], capture_output=True, text=True, cwd=root)
print(r.stdout.strip().splitlines()[-1] if r.stdout.strip() else r.stderr)
expect(r.returncode == 0 and 'MISMATCH' not in r.stdout and 'ERROR' not in r.stdout, 'data/claims.tsv: no mismatch and no error')
lines = [l for l in (root / 'data/claims.tsv').read_text().splitlines() if l and not l.startswith('#')][1:]
kinds = {l.split('\t')[6] for l in lines}
expect(kinds <= {'data', 'param', 'count', 'bound', 'literature', 'derived', 'disagrees', 'untraced'}, f'every claim has a known kind ({sorted(kinds)})')
expect(len(lines) > 1500, f'claims.tsv lists the numbers of the main text and of the supplement ({len(lines)} rows)')

sys.exit(1 if failures else 0)
