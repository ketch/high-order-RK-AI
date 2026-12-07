"""Exact (over Q): a system of functionals with two free rows and 7 rows in all (Section 5 of NOTES.md).
Run: python3 example7.py
A row is a vector in the basis r1..r7; nu is its sequence (nu_1..nu_{k+1}).  E_i: f -> i-fold integral of f at xi = 1, nu_j = 1/(j+i)!"""
import sympy as sp
from math import factorial as F
Q = sp.Rational; k = 16; c, c1, c3 = Q(3), Q(5), Q(7)
E = lambda i: sp.Matrix([Q(1, F(j + i)) for j in range(1, k + 2)]).T
X = lambda l: sp.Matrix([Q(int(j == l)) for j in range(1, k + 2)]).T
S = lambda a: a[:, 1:]                                                       # nu_j(rA) = nu_{j+1}(r)
T = lambda a: sp.Matrix([[(j + 1)*a[j] for j in range(1, k + 1)]])           # nu_j(rD) = (j+1) nu_{j+1}(r)
cut = lambda a: a[:, :k]
u1, u2, e5, e6, e7 = sp.symbols('u1 u2 e5 e6 e7')
def build(e5, e6, e7):
    return [E(4), E(3), X(1) + E(2), -X(1)/c + E(2)/(1 - c), X(2) + e5*X(1), E(1) + e6*X(1), E(0) + e7*X(1)]
free = (0, 2); node = {1: 1, 3: c, 4: 0, 5: 1, 6: 1}
def matrices(R):
    Z = sp.Matrix.vstack(*[cut(r) for r in R]); assert Z.rank() == 7
    G = (Z*Z.T).inv(); co = lambda a: (a*Z.T*G).applyfunc(sp.expand)
    A, D = {}, {}
    for i in range(7):
        if i in free: continue
        A[i], D[i] = co(S(R[i])), co(T(R[i]))
        assert (A[i]*Z - S(R[i])).is_zero_matrix and (D[i]*Z - T(R[i])).is_zero_matrix    # S, T map W into V
        assert all(A[i][j] == 0 for j in range(i, 7)) and all(D[i][j] == 0 for j in range(i + 1, 7)) and D[i][i] == node[i]
    return A, D
ok = None
for e6v in [Q(a, b) for b in (1, 2, 3) for a in range(-6, 7)]:
    A, D = matrices(build(Q(0), e6v, Q(0)))
    Dt = sp.zeros(7, 7)
    for i in D: Dt[i, :] = D[i]
    Dt[0, 0] = c1; Dt[2, 2] = c3; Dt[2, 0] = u1; Dt[2, 1] = u2
    # D diagonalizable: the product of (D - node) over the distinct nodes vanishes
    M = sp.eye(7)
    for x in (c1, c3, c, Q(0), Q(1)): M = (M*(Dt - x*sp.eye(7))).applyfunc(sp.expand)
    eqs = [x for x in M if x != 0]; sol = sp.solve(eqs, [u1, u2], dict=True) if eqs else [{}]
    if sol: ok = (e6v, sol); break
print('diagonalizable extension:', ok); assert ok
Dn = Dt.subs(ok[1][0]).subs({u1: 0, u2: 0}); assert Dn.is_diagonalizable()
print('nodes', [Dn[i, i] for i in range(7)]); print(Dn)
Am = sp.Matrix.vstack(*[A[i] for i in sorted(A)]); assert Am.rank() == 5     # A is injective on W: no row is killed
print('7 rows, 2 free, A strictly lowering, D diagonalizable, all moment relations hold for j <=', k)
