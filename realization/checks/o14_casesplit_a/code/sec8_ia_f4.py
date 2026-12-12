"""Independent check of one opposite-state exclusion of README Section 8: opposite end I-alpha with flag F4.
The opposite stage-nine row is N = B(J^2 f, .), f the endpoint shape with parameters (b,k) on P_m(b,k) = 0.
I-alpha: n_j/(j(j-1)), j = 3..6, geometric (three Hankel minors).  For each minor take Res_k with P_m and
then the gcd in b; expect only integer factors."""
import sympy as S, sys
from polyops import *
from sec8_curve import Fshape, phys, b, k
m = int(sys.argv[1])
f = phys(Fshape(m, b), k)
rows = []
for (a, d) in [(0, 1), (1, 1), (0, 2), (1, 2), (0, 3)]:
    h = f
    for _ in range(d): h = J(h)
    rows.append([S.expand(B(T(h, a), mono(j))) for j in range(1, 6)])
det = S.factor(S.Matrix(rows).det())
P = [p for p, e in S.factor_list(det)[1] if S.degree(p, k) > 1][0]
n = {j: S.expand(B(J(J(f)), mono(j))/(j*(j-1))) for j in range(3, 7)}
minors = [n[3]*n[5]-n[4]**2, n[4]*n[6]-n[5]**2, n[3]*n[6]-n[4]*n[5]]
g = None
for i, mi in enumerate(minors):
    mi = S.numer(S.together(mi))
    r = S.Poly(S.resultant(S.Poly(mi, k), S.Poly(P, k)).as_expr(), b)
    print("minor %d: Res_k degree in b %d" % (i, r.degree()), flush=True)
    g = r if g is None else S.Poly(S.gcd(g.as_expr(), r.as_expr()), b)
print("[X] m=%d, opposite I-alpha F4: gcd in b of the three resultants:" % m, S.factor(g.as_expr()))
