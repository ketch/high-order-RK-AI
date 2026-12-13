"""Checker A: run the author's p4run.py unchanged, with logging wrappers around p4lib.testB and the split_eval
that testB uses for the quadratic in y (no change of any decision).  It shows which branch of testB was taken
for the quadratic: a call of split_eval('y') means that the quadratic had a unit leading coefficient and a unit
discriminant (two distinct finite roots at every point); otherwise y = infinity or a double root was used.

  python3 instr_run.py AUTHORDIR exact A,B1        (same arguments as p4run.py after AUTHORDIR)
"""
import sys, runpy
adir = sys.argv[1]; sys.path.insert(0, adir)
import exring, p4lib
cnt = {'testB': 0, 'split_eval y': 0, 'y components': {}}
_split, _testB = p4lib.split_eval, p4lib.testB


def split_logged(base, m, name, fn, log=None):
    if name == 'y': cnt['split_eval y'] += 1
    out = _split(base, m, name, fn, lambda s: print('    [instr]', s, flush=True))
    if name == 'y':
        key = tuple(sorted(R.d for R, _ in out)); cnt['y components'][key] = cnt['y components'].get(key, 0) + 1
        print('    [instr] quadratic in y over a ring of degree %d: components of degrees %s' % (base.degree(), key), flush=True)
    return out


def testB_logged(R, U, U7, detail=None):
    cnt['testB'] += 1
    return _testB(R, U, U7, detail)


p4lib.split_eval = split_logged; p4lib.testB = testB_logged
sys.argv = [adir + '/p4run.py'] + sys.argv[2:]
try:
    runpy.run_path(adir + '/p4run.py', run_name='__main__')
finally:
    print('[instr] calls of testB that returned or raised:', cnt['testB'], '| calls of split_eval for y:', cnt['split_eval y'],
          '| components of R[y]/(quadratic) (degrees):', cnt['y components'], flush=True)
