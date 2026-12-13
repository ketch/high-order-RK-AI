"""Step 6 (spot check): README Sec. 8 'The opposite stage-nine row', opposite end I-alpha F4.
N = B(J^2 f, .) with f the physical endpoint quintic; I-alpha: n_j/(j(j-1)), j = 3..6, geometric
(three 2x2 Hankel minors); resultant in k with P_m; gcd in b."""
import pickle
from math import factorial
import sympy as S
from s8lib import b, k, phys
from flintutil import to_fl, to_sym, factors

Pm = {m: S.sympify(v) for m, v in pickle.load(open('Pm.pkl', 'rb')).items()}
for m in (1, 2):
    f = phys(m)
    n = {j: S.expand(sum(fi * S.Rational(factorial(i) * factorial(j), factorial(i + j + 3)) for i, fi in enumerate(f)))
         for j in range(1, 7)}
    a = {j: n[j] / (j * (j - 1)) for j in range(3, 7)}
    mins = [a[3] * a[5] - a[4]**2, a[3] * a[6] - a[4] * a[5], a[4] * a[6] - a[5]**2]
    P = to_fl(Pm[m], ('b', 'k'))
    g = None
    for mm in mins:
        r = to_fl(mm, ('b', 'k')).resultant(P, 'k')
        r = to_fl(to_sym(r), ('b',))
        g = r if g is None else g.gcd(r)
    print('m', m, 'opposite I-alpha F4: gcd of the three norms =',
          [(S.factor(to_sym(q)), e) for q, e in factors(g)], flush=True)
