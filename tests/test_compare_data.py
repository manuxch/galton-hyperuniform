#!/usr/bin/env python3
"""scripts/reproduce/compare_data.py: the comparison rules, on synthetic tables, and the spec against data/.

    test_compare_data.py REPO_ROOT

1. numeric: a table equal to the reference passes; a change within rtol passes; a change beyond rtol, a different token and a
   different number of rows are DIFF (exit status 1). Header lines ('#') are not compared. Bracketed errors (0.5[0.1]) are numbers.
2. exact: any textual difference is DIFF.
3. stat: a few outliers within the allowed fraction are CONSISTENT; many outliers are DIFF; --bit-identical turns the table into numeric.
4. manual and optional rows: SKIP (exit status 0); a missing table that is not optional is MISSING (exit status 1).
5. The spec of the repository covers every table of data/ (--check-spec) and the reference data are consistent with themselves
   (every non-manual table compared with itself passes).
"""
import subprocess
import sys
import tempfile
from pathlib import Path

root = Path(sys.argv[1]).resolve()
script = root / 'scripts/reproduce/compare_data.py'
failures = 0


def expect(cond, what):
    global failures
    print(('ok    ' if cond else 'FAIL  ') + what)
    failures += not cond


def run(*args):
    return subprocess.run([sys.executable, str(script), *args], capture_output=True, text=True)


def write(d, stage, name, text):
    p = Path(d) / stage
    p.mkdir(parents=True, exist_ok=True)
    (p / name).write_text(text)


ROWS = ''.join(f'{i} {i * 0.5:.4f}[{0.01 * i:.3f}] a{i}\n' for i in range(1, 21))
SPEC = ('# synthetic\n'
        's\tnum.dat\tnumeric\t1e-6\t0\t-\n'
        's\ttxt.dat\texact\t0\t0\t-\n'
        's\tstat.dat\tstat\t0.1\t0\t-\n'
        's\tman.dat\tmanual\t0\t0\tthird-party data\n'
        's\topt.dat\tnumeric\t1e-6\t0\toptional: needs a package\n'
        's\tgone.dat\tnumeric\t1e-6\t0\t-\n')

with tempfile.TemporaryDirectory() as t:
    t = Path(t)
    ref, new, spec = t / 'ref', t / 'new', t / 'spec.tsv'
    spec.write_text(SPEC)
    for name in ('num.dat', 'txt.dat', 'stat.dat'):
        write(ref, 's', name, '# header of the reference\n' + ROWS)
    write(ref, 's', 'man.dat', ROWS)
    write(ref, 's', 'opt.dat', ROWS)
    write(ref, 's', 'gone.dat', ROWS)

    def compare(only, text, *extra):
        write(new, 's', only, text)
        return run('--stage', 's', '--only', only, '--new', str(new), '--ref', str(ref), '--spec', str(spec), *extra)

    r = compare('num.dat', '# another header\n' + ROWS)
    expect(r.returncode == 0 and 'PASS' in r.stdout, 'numeric: equal table passes, header ignored')
    r = compare('num.dat', ROWS.replace('10 5.0000', '10 5.0000001'))
    expect(r.returncode == 0, 'numeric: change within rtol passes')
    r = compare('num.dat', ROWS.replace('10 5.0000', '10 5.0100'))
    expect(r.returncode == 1 and 'DIFF' in r.stdout, 'numeric: change beyond rtol is DIFF')
    r = compare('num.dat', ROWS.replace('a3', 'b3'))
    expect(r.returncode == 1, 'numeric: a different token is DIFF')
    r = compare('num.dat', ROWS.replace('[0.050]', '[0.060]'))
    expect(r.returncode == 1, 'numeric: the number inside brackets is compared')
    r = compare('num.dat', ROWS + '21 10.5 a21\n')
    expect(r.returncode == 1, 'numeric: an extra row is DIFF')
    r = compare('txt.dat', ROWS.replace('10 5.0000', '10 5.00000'))
    expect(r.returncode == 1, 'exact: a textual difference is DIFF')
    r = compare('txt.dat', ROWS)
    expect(r.returncode == 0, 'exact: equal table passes')

    lines = ROWS.splitlines()
    few = '\n'.join(l.replace(' 0.', ' 7.', 1) if i < 1 else l for i, l in enumerate(lines)) + '\n'   # 1 of 20 rows off
    many = '\n'.join(l.replace(' ', ' 9', 1) if i % 2 == 0 else l for i, l in enumerate(lines)) + '\n'  # half of the rows off
    r = compare('stat.dat', few)
    expect(r.returncode == 0, 'stat: an isolated outlier is within the allowed fraction')
    r = compare('stat.dat', many)
    expect(r.returncode == 1, 'stat: many outliers are DIFF')
    r = compare('stat.dat', ROWS.replace('10 5.0000', '10 5.0100'), '--bit-identical')
    expect(r.returncode == 1, 'stat: --bit-identical compares as numeric')

    r = run('--stage', 's', '--only', 'man.dat', '--new', str(new), '--ref', str(ref), '--spec', str(spec))
    expect(r.returncode == 0 and 'SKIP' in r.stdout and 'third-party data' in r.stdout, 'manual: SKIP with the reason')
    r = run('--stage', 's', '--only', 'num.dat', '--new', str(new), '--ref', str(ref), '--spec', str(spec), '--skip', 'num.dat')
    expect(r.returncode == 0 and 'SKIP' in r.stdout, '--skip: a table the run did not regenerate is SKIP')
    (new / 's' / 'opt.dat').unlink(missing_ok=True)
    r = run('--stage', 's', '--only', 'opt.dat', '--new', str(new), '--ref', str(ref), '--spec', str(spec))
    expect(r.returncode == 0 and 'SKIP' in r.stdout, 'optional: not regenerated is SKIP')
    (new / 's' / 'gone.dat').unlink(missing_ok=True)
    r = run('--stage', 's', '--only', 'gone.dat', '--new', str(new), '--ref', str(ref), '--spec', str(spec))
    expect(r.returncode == 1 and 'MISSING' in r.stdout, 'missing table is MISSING')

r = run('--check-spec')
expect(r.returncode == 0, 'repository spec covers every table of data/')
r = run('--new', str(root / 'data'), '--ref', str(root / 'data'), '--quiet')
expect(r.returncode == 0, 'data/ compared with itself: no DIFF or MISSING')
print('failures:', failures)
sys.exit(1 if failures else 0)
