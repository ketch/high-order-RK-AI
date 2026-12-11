"""checker A: is the condition C(p) = 0 independent of x11?  For a seed (opening as in exact_build.py / sweep.py), compute C(p)
over Q(p) for several fixed nodes x11 and print the factorization of its numerator with the roots of the linear factors."""
import sys, random
sys.path.insert(0, '.')
from flint import fmpq
from gengine import QField, RFField, embed
from construct import opening, middle, PAT7
Q, R = QField(), RFField()
mode, seed = sys.argv[1], int(sys.argv[2])
rnd = random.Random(seed)
if mode == 'eb':                       # as exact_build.py / xind.py
    while True:
        try:
            S8, y, c1, c2 = opening(7, Q, rnd, PAT7); break
        except AssertionError:
            pass
else:                                  # as sweep.py
    S8, y, c1, c2 = opening(7, Q, rnd, PAT7)
S8r = embed(S8, R, R.from_q)
h = [R.from_q(a) + R.p * R.from_q(b) for a, b in zip(c1, c2)]
for x11 in [fmpq(v) for v in (-149, 7, 13, 101)] + [fmpq(-149, 2), fmpq(5, 3), fmpq(-22, 7)]:
    if any(x11 == u for u in S8.used) or x11 == y:
        continue
    try:
        _, _, _, C, _ = middle(S8r, R.from_q(y), h, R.from_q(x11))
    except AssertionError as e:
        print('x11 = %s: failed: %s' % (x11, e)); continue
    _, fac = C.n.factor()
    print('x11 = %-8s numerator degree %d; factors: %s' % (x11, C.n.degree(),
          [(g.degree(), e, str(-g[0] / g[1]) if g.degree() == 1 else '-') for g, e in fac]), flush=True)
