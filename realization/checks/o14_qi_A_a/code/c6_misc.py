"""(1) D1 configuration: U = <Jv0, (t-1)v0>, v0 = Jq_D. rank(U + tU + JU) and its annihilator in V_7^*.
(2) P4, case A': dim Q_2(b) = 6 at every P4 point, b = (t-y) q, k = k(y), quartic(y) = 0 (exact, mod the irreducible quartic)."""
import sympy as sp
from lib import t, J, mat, Q2, qD, qII
v0 = J(sp.expand(qD()))
U = [J(v0), sp.expand((t - 1)*v0)]
gens = U + [sp.expand(t*x) for x in U] + [J(x) for x in U]
M = mat(gens, 1, 7)
print('(1) rank of U+tU+JU:', M.rank())
d0 = [1] + [0]*6
d1 = [j for j in range(1, 8)]
dd1 = [j*(j - 1) for j in range(1, 8)]
for nm, f in [("f'(0)", d0), ("f'(1)", d1), ("f''(1)", dd1)]:
    print("   ", nm, 'kills U+tU+JU:', all(x == 0 for x in (M*sp.Matrix(f))))
print('   annihilator dimension = 7 - rank =', 7 - M.rank())
y = sp.symbols('y')
quart = 8*y**4 - 48*y**3 + 109*y**2 - 105*y + 35
k = -(8*y**3 - 36*y**2 + 49*y - 21)/sp.Integer(7)
b = sp.expand((t - y)*qII(k))
M = mat(Q2(b), 1, 7)
for drop in range(7):
    D = sp.expand(M[:, [c for c in range(7) if c != drop]].det())
    r = sp.rem(sp.numer(sp.together(D)), quart, y)
    if r != 0:
        print('(2) P4: 6x6 minor of Q_2(b) (dropping t^%d) is nonzero mod the irreducible quartic => dim Q_2(b) = 6' % (drop + 1))
        break
