"""hj_example.py: char-0 examples W = <p, Jp, ..., J^(x-1) p> (p vanishing at 0); prints x, b = dim Q_1(W) - x, dim(W + JW),
whether W contains a monomial, and Lemma I via lemI_own.test (exact over Q).  H_J fails when dim(W + JW) < x + b."""
import sys, os
from fractions import Fraction
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here); sys.path.insert(0, os.path.join(here, '..', 'growth14_a'))
import myclosure as MC, lemI_own as LO
F = MC.Field(0)
def J(p): return [Fraction(0)] + [Fraction(a, 1) / (m + 1) for m, a in enumerate(p)]     # index m <-> t^m
for p, x in [([0, 1, 1], 3), ([0, 1, 0, 1], 3), ([0, 1, 2, 0, 1], 4), ([0, 1, 1], 5), ([0, 2, 0, 3, 1], 5)]:
    W = [p]
    for _ in range(x - 1): W.append(J(W[-1]))
    n = len(W[-1]) + 2
    W = [list(w) + [Fraction(0)] * (n - len(w)) for w in W]
    Jw = [J(w)[:n] for w in W]; Tw = [([Fraction(0)] + list(w))[:n] for w in W]
    assert all(w[-1] == 0 for w in W)
    mono = any(MC.rank(F, W + [[int(i == m) for i in range(n)]]) == len(W) for m in range(n))
    S = LO.setup_vec(F, W, Jw, Tw)
    r = LO.test(F, None, None, S) if not mono else None
    print('p =', p, 'x', S[0], 'b', S[1] - S[0], 'dim(W+JW)', MC.rank(F, W + Jw), 'H_J', S[5], 'monomial in W', mono, 'Lemma I test', r)
