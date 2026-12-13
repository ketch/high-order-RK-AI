"""Own check of the delta-zero argument of round 10 ("Exhausting the possible denominators", step 5).

Input: the round-8 file iib (30 polynomials in k, X; index meaning as used by round 10's
generic.py/main.py: 0-3 E_0..E_3, 4-6 T numerator (D^0..D^2), 7-9 s numerator, 10-13 beta
numerator, 14-16 u, 17-22 n_1..n_6, 25 delta).
Method (different from identities.py, which divides by delta): delta is linear in k and
irreducible, so f is divisible by delta iff f(K(X), X) = 0 with K = (4X^3-9X^2+5X)/(6X^2-15X+10).
"""
import sys
import sympy as S
from fractions import Fraction
k, X, D = S.symbols('k X D')
def read(path):
    it = iter(open(path).read().split())
    polys = []
    for _ in range(30):
        n = int(next(it)); f = 0
        for _ in range(n):
            i, j, a, b = (int(next(it)) for _ in range(4))
            f += S.Rational(a, b) * k**i * X**j
        polys.append(S.expand(f))
    return polys
F = read(sys.argv[1])
delta = F[25]
assert S.expand(delta - (k*(6*X**2-15*X+10) - 4*X**3 + 9*X**2 - 5*X)) == 0
assert S.Poly(delta, k, X).is_irreducible
K = (4*X**3 - 9*X**2 + 5*X) / (6*X**2 - 15*X + 10)
on = lambda f: S.cancel(S.together(f.subs(k, K)))
n = [None] + F[17:23]
for j in range(2, 7):
    assert on(n[j] - X**(j-1) * n[1]) == 0
print('n_j = X^(j-1) n_1 on delta = 0, j = 2..6: ok')
ev = lambda lo, hi: sum(F[i] * D**(i - lo) for i in range(lo, hi))
Tn, sn, bn, u = ev(4, 7), ev(7, 10), ev(10, 14), ev(14, 17)
assert on(Tn - X*u) == 0 and on(sn - 2*u) == 0
print('T_num - X u and s_num - 2 u vanish on delta = 0: ok')
uq = on(u)
assert S.cancel(uq.subs(D, X)) == 0 and S.cancel(S.diff(uq, D).subs(D, X)) == 0
print('u has the double root D = X on delta = 0: ok; u on delta=0 factors as', S.factor(uq))
print('beta numerator on delta = 0 (not needed to vanish identically):', S.factor(on(bn)))
print('n_1 on delta = 0:', S.factor(on(n[1])))
# Algebra of the argument with a formal element e of the ideal (delta) in the local ring:
# n_j = X^(j-1) n1 + e a_j, T = X + e tt, s = 2 + e ss; deduce beta and n_0, then M.
e, n1, c, Dd, tt, ss = S.symbols('e n1 c D tt ss')
a = S.symbols('a1:7'); beta, n0 = S.symbols('beta n0')
N = [n0] + [X**(j-1)*n1 + e*a[j-1] for j in range(1, 7)]
N[1] = n1 + e*a[0]
T = X + e*tt; s = 2 + e*ss
def row(j):  # rows j = 2..6 of the README (n_0 enters row 2)
    return j*(j-1)*Dd*T*N[j-2] + j*(Dd*s - (j+1)*(Dd+T))*N[j-1] + ((j+1)*(j+2-s) - beta)*N[j]
r3 = S.expand(row(3))
assert S.expand(r3.subs(e, 0) + beta*X**2*n1) == 0          # row 3 = -beta X^2 n1 + O(e)
print('row 3 mod e: -beta X^2 n1, so beta = O(e) when X n1 is a unit')
b1 = S.Symbol('b1')
r2 = S.expand(row(2).subs(beta, e*b1))
sol = S.solve(r2, n0)[0]
assert S.cancel(sol.subs(e, 0) - n1/X) == 0
print('row 2 gives n_0 = n_1/X + O(e) when D X is a unit')
n0s = sol
U = [None] + [c**(j-1)*N[j] for j in range(1, 7)]
w = c*T
U0 = n0s/c          # U_0 = A.U = n_0/c by the scale equation n_0 = sum A_j c^j n_j
M = [S.cancel(1*(w*U0 - U[1]))] + [S.cancel(j*(w*U[j-1] - U[j])) for j in range(2, 7)]
for j, m in enumerate(M, 1):
    num, den = S.fraction(S.together(m.subs(N[0], n0s)))
    assert S.expand(num.subs(e, 0)) == 0 and S.expand(den.subs(e, 0)) != 0
print('M_1..M_6 = O(e): ok (M_0 = A.M follows)')
