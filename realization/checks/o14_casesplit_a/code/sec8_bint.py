"""Factor P_m(b0,k) at integer b0 (determinant computed after substituting b0; the factor k^6 removed)."""
import sympy as S
from polyops import *
from sec8_curve import Fshape, phys, k
for m in (1, 2):
    for b0 in range(-5, 3):
        f = phys(Fshape(m, S.Integer(b0)), k)
        rows = []
        for (a, d) in [(0, 1), (1, 1), (0, 2), (1, 2), (0, 3)]:
            h = f
            for _ in range(d): h = J(h)
            rows.append([S.expand(B(T(h, a), mono(j))) for j in range(1, 6)])
        det = S.factor(S.Matrix(rows).det())
        print("m=%d b=%d: determinant factors in k" % (m, b0), [(S.degree(p, k), e, p if S.degree(p, k) <= 1 else '') for p, e in S.factor_list(det)[1]], flush=True)
