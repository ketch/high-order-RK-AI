"""Check A: the caveat of realization/zhang_review/DIRK.md (an origin row need not be a literal zero row).
Example: 3-stage lower triangular A with rows (g,0,0), (1,-1,0), alpha*(1,-1,0); c = A1; u = e_3 - alpha e_2.
Also checks that the change of basis of [D] Lemma 2 (T = I with row 3 replaced by u) makes row 3 zero but
changes eta = 1 into T1 != 1, so the transformed tableau is no longer an RK tableau with c = A1 (componentwise
products of the nonlinear order conditions are not preserved).  Exact arithmetic.  Usage: python3 origin_row.py"""
from fractions import Fraction as Fr
import sympy as sp
g, al = Fr(1, 3), Fr(2)
A = sp.Matrix([[g, 0, 0], [1, -1, 0], [al, -al, 0]])
c = A * sp.ones(3, 1); C = sp.diag(*c)
u = sp.Matrix([[0, -al, 1]])
print('c =', list(c), ' uA =', list(u*A), ' uC =', list(u*C))
print('literal zero rows:', [i+1 for i in range(3) if all(x == 0 for x in A.row(i))])
T = sp.eye(3); T[2, :] = u
print('T commutes with C:', T*C == C*T)
Ap = T*A*T.inv(); eta = T*sp.ones(3, 1)
print('A\' = T A T^-1 =', Ap.tolist(), '  row 3 zero:', all(x == 0 for x in Ap.row(2)))
print('eta\' = T 1 =', list(eta), '  A\'eta\' == C eta\':', Ap*eta == C*eta)
# linear words agree: b w(A,C) 1 = b' w(A',C) eta' for any b, b' = b T^-1
b = sp.Matrix([[sp.Rational(1, 5), sp.Rational(2, 7), sp.Rational(-1, 3)]]); bp = b*T.inv()
w = lambda M: M*C*M*C*C*M
print('linear word preserved:', (b*w(A)*sp.ones(3, 1))[0] == (bp*w(Ap)*eta)[0])
# a nonlinear weight is not preserved in general: tree [[.],[.]], weight b ((A A 1) o (A A 1))
v = A*A*sp.ones(3, 1); vp = Ap*Ap*eta
lhs = (b * sp.Matrix([x*x for x in v]))[0]; rhs = (bp * sp.Matrix([x*x for x in vp]))[0]
print('weight of [[.],[.]]: original', lhs, ' transformed', rhs, ' equal:', lhs == rhs)
