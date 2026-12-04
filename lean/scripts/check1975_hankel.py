"""Independent sanity check of the Hankel matrices hank(a,b,q)_{ij} = catMom(b, i+j+a), i,j<q
(blueprint Sec. 3).  Exact rational Cholesky (LDL^T): all pivots > 0  <=>  positive definite.
Also: the three blocks H1, H2, H3 of the blueprint are positive multiples of hank with
(a,b) = (m, n+1), (m+1, n), (m+1, n), and catMom(b,k) equals the beta integral (sympy)."""
import sys
from fractions import Fraction as Fr
from math import factorial
import sympy as sp


def catMom(n, k):
    return Fr(factorial(k), factorial(n + k + 1))


def ldl_pivots(M):
    M = [row[:] for row in M]
    q = len(M)
    piv = []
    for k in range(q):
        pk = M[k][k]
        piv.append(pk)
        if pk == 0:
            return piv
        for i in range(k + 1, q):
            f = M[i][k] / pk
            for j in range(k, q):
                M[i][j] -= f * M[k][j]
    return piv


ok = True
for q in range(1, 13):
    for a in range(0, 9):
        for b in range(0, 9):
            H = [[catMom(b, i + j + a) for j in range(q)] for i in range(q)]
            if not all(x > 0 for x in ldl_pivots(H)):
                ok = False
print("hank(a,b,q) positive definite (all LDL pivots > 0), 1<=q<=12, 0<=a,b<=8:", ok)

ok2 = True
for m in range(0, 5):
    for n in range(0, 5):
        for i in range(1, 7):
            for j in range(1, 7):
                H1 = Fr(factorial(i + j + m - 2), factorial(m) * factorial(i + j + m + n))
                H2 = Fr(factorial(i + j + m - 1), factorial(m + 1) * factorial(i + j + m + n))
                H3 = Fr(factorial(i + j + m - 1), factorial(m) * factorial(i + j + m + n))
                I, J = i - 1, j - 1
                ok2 &= H1 == catMom(n + 1, I + J + m) / factorial(m)
                ok2 &= H2 == catMom(n, I + J + m + 1) / factorial(m + 1)
                ok2 &= H3 == catMom(n, I + J + m + 1) / factorial(m)
print("H1 = hank(m,n+1)/m!, H2 = hank(m+1,n)/(m+1)!, H3 = hank(m+1,n)/m! (1<=i,j<=6, m,n<=4):", ok2)

x = sp.Symbol('x')
ok3 = all(sp.integrate(x ** k * (1 - x) ** b / sp.factorial(b), (x, 0, 1)) == sp.Rational(factorial(k), factorial(b + k + 1))
          for k in range(0, 8) for b in range(0, 5))
print("catMom(b,k) = int_0^1 x^k (1-x)^b / b! dx, k<=7, b<=4:", ok3)
sys.exit(0 if ok and ok2 and ok3 else 1)
