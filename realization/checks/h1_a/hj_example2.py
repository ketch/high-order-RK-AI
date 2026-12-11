"""hj_example2.py: search J-chains W = <p, ..., J^(x-1) p> over Q (p = t + a t^2 + c t^3, small integers) for H_J failures with
b = 3, x >= 5 and with b = 4, x >= 7; exact Lemma I test (lemI_own) on each failure found."""
import sys, os, itertools
from fractions import Fraction
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here); sys.path.insert(0, os.path.join(here, '..', 'growth14_a'))
import myclosure as MC, lemI_own as LO
F = MC.Field(0)
def J(p): return [Fraction(0)] + [Fraction(a, 1) / (m + 1) for m, a in enumerate(p)]
found = {}
for a, c, d in itertools.product(range(-2, 3), range(-2, 3), range(0, 2)):
    p = [0, 1, a, c, d]
    for x in range(5, 9):
        W = [p]
        for _ in range(x - 1): W.append(J(W[-1]))
        n = len(W[-1]) + 2
        W = [list(w) + [Fraction(0)] * (n - len(w)) for w in W]
        Jw = [J(w)[:n] for w in W]; Tw = [([Fraction(0)] + list(w))[:n] for w in W]
        if any(MC.rank(F, W + [[int(i == m) for i in range(n)]]) == len(W) for m in range(n)): continue
        S = LO.setup_vec(F, W, Jw, Tw); b = S[1] - S[0]
        if S[5] or not ((b == 3 and x >= 5) or (b == 4 and x >= 7)): continue
        if (b, x) in found: continue
        r = LO.test(F, None, None, S); found[(b, x)] = (p, r)
        print('p =', p, 'x', x, 'b', b, 'H_J', S[5], 'Lemma I', r['lemI'], r, flush=True)
print('done; (b, x) with an H_J failure:', sorted(found))
