"""states3.py: test of the statements of NOTES.md about single states, on sequences of events.   python3 states3.py mod | python3 states3.py FILE ...
The events come from ../../checks/dirk_lower2b/rules2b.py (A new a-stage, o old a-stage, B new b-stage, n new c-stage, d / D down b- / c-stage, - idle b- or c-stage).
Tested (type O, any growth numbers g, h):  no a-stage later, b = 2: x <= 3 if no b-stage is left, x <= 5 if at most one is left;
 X = 0: one a-stage, at most two b-stages: at most 5 rows; at most two a-stages and two b-stages: at most 8 rows.
An idle b-stage is not recognized, so "left" is an upper bound (the test is weaker there)."""
import sys, os, io, contextlib, random, re
from collections import Counter
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'checks', 'dirk_lower2b'))
import rules2b as R
import numpy as np
st = Counter()
def test(txt):
    for m in re.finditer(r'type (\w) k = (\d+): d = \d+, g,h = (\d+),(\d+), K = (\d+), new (\d+): (\S+)', txt):
        if m[1] != 'O': continue
        h, K, new, ev = int(m[4]), int(m[5]), int(m[6]), m[7]
        if new != K: st['sequence not complete, skipped'] += 1; continue
        x, b, X, na, nb, rows = K, 1, 0, 0, 0, 0
        for i, e in enumerate(ev):
            if e in 'ABn': x -= 1
            if e == 'A': b += 1
            if e in 'dD': b -= 1
            na += e in 'Ao'; nb += e in 'Bd'
            if e in 'odD': X = 1
            if not X:
                rows += 1
                if na == 1 and nb <= 2: st['one a-stage, %d b-stages, X = 0, rows %d' % (nb, rows)] += 1; assert rows <= 5
                if na == 2 and nb == 2: st['two a-stages, two b-stages, X = 0, rows %d' % rows] += 1; assert rows <= 8
            if x > 0 and b == 2 and not set('Ao') & set(ev[i+1:]):
                left = h-nb; st['b = 2, no a-stage later, b-stages left %s: x = %d' % (left if left < 2 else '>= 2', x)] += 1
                if left == 0: assert x <= 3, ev
                if left == 1: assert x <= 5, ev
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    if sys.argv[1:] == ['mod']:
        F = R.ModF(); rng = random.Random(11); stat = Counter()
        def run(A, d, kmax): A, d, z = R.reach(F, A, d, np.ones(len(d), dtype=np.int64)); R.check(F, A, d, z, kmax, stat, 'system')
        for _ in range(60): run(*R.dsum([R.theta_chain(rng.randint(1, 5), rng.choice([1, 1, 2, -1]) % R.P, rng.choice([0, 1, 'mid', 'trap'])) for _ in range(rng.randint(2, 6))]), 8)
        for _ in range(250): run(*R.tree(rng.randint(8, 18), rng), 9)
    else:
        sys.argv = ['rules2b.py']+sys.argv[1:]; import runpy; runpy.run_path(R.__file__, run_name='__main__')
test(buf.getvalue()); print('no violation')
for k, v in sorted(st.items()): print('%6d  %s' % (v, k))
