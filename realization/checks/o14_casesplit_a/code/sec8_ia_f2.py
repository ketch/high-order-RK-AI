"""Independent check of the opposite-state exclusion I-alpha with flag genuine F2 (README Section 8):
N = B((t-z)Jf, .); the normalized moments n_j/(j(j-1)), j = 3..6, are geometric with ratio c (opposite opening
node), linear in z; z eliminated by 2x2 minors; with B(J^4 f, t^2 (t-c)^2) = 0 eliminate c, then k against P_m."""
import sympy as S, sys
from polyops import *
from sec8_curve import Fshape, phys, b, k
z, c = S.symbols('z c')
m = int(sys.argv[1])
f = phys(Fshape(m, b), k)
rows = []
for (a, d) in [(0, 1), (1, 1), (0, 2), (1, 2), (0, 3)]:
    h = f
    for _ in range(d): h = J(h)
    rows.append([S.expand(B(T(h, a), mono(j))) for j in range(1, 6)])
Pm = [p for p, e in S.factor_list(S.factor(S.Matrix(rows).det()))[1] if S.degree(p, k) > 1][0]
Nf = mul(lin(z), J(f))
v = {j: S.expand(B(Nf, mono(j))/(j*(j-1))) for j in range(3, 7)}
e = [S.expand(v[j+1] - c*v[j]) for j in (3, 4, 5)]
al = [S.Poly(x, z).coeff_monomial(1) for x in e]; be = [S.Poly(x, z).coeff_monomial(z) for x in e]
minors = [S.expand(al[i]*be[j] - al[j]*be[i]) for i, j in ((0, 1), (0, 2), (1, 2))]
q = {4: S.Integer(1), 3: -2*c, 2: c**2}
Q4 = S.expand(B(J(J(J(J(f)))), q))
g = None
for i, mi in enumerate(minors):
    mi = S.numer(S.together(mi)); Qn = S.numer(S.together(Q4))
    r1 = S.resultant(S.Poly(mi, c), S.Poly(Qn, c)).as_expr()
    r2 = S.Poly(S.resultant(S.Poly(r1, k), S.Poly(Pm, k)).as_expr(), b)
    print("minor %d: degree in b %d" % (i, r2.degree()), flush=True)
    g = r2 if g is None else S.Poly(S.gcd(g.as_expr(), r2.as_expr()), b)
    print("   running gcd:", S.factor(g.as_expr()), flush=True)
