"""Beta-moment Hankel matrices of Theorem 4.3 / (4.1) (blueprint Sec. 4.4).

H(a,b,q)_{ij} = catMom(b, i+j+a) = (i+j+a)!/(b+i+j+a+1)!   (0-based i,j < q)
             = int_0^1 x^(i+j+a) (1-x)^b / b! dx.
The three matrices of the proof are positive multiples of H(m, n+1, q) (U1V1) and
H(m+1, n, q) (U2V2 and the corrected U3V3). Checks: det != 0 and > 0 (exact), and the
leading principal minors are > 0 (positive definiteness), for small a, b, q; plus a check that
the moment formula agrees with the integral (sympy integrate) for a few cases.
"""
import sympy as sp
from math import factorial


def H(a, b, q):
    return sp.Matrix(q, q, lambda i, j: sp.Rational(factorial(i + j + a), factorial(b + i + j + a + 1)))


def main():
    x = sp.Symbol('x')
    for a in range(0, 4):
        for b in range(0, 4):
            for k in range(0, 4):
                I = sp.integrate(x ** (k + a) * (1 - x) ** b / sp.factorial(b), (x, 0, 1))
                assert I == sp.Rational(factorial(k + a), factorial(b + k + a + 1))
    print("catMom(b,k) == int_0^1 x^k (1-x)^b/b! dx for k<=6, b<=3: OK")
    worst = None
    for q in range(1, 9):
        for a in range(0, 7):
            for b in range(0, 7):
                M = H(a, b, q)
                minors = [M[:k, :k].det() for k in range(1, q + 1)]
                assert all(mm > 0 for mm in minors), (a, b, q)
                dt = minors[-1]
                if worst is None or dt < worst[0]:
                    worst = (dt, a, b, q)
    print("H(a,b,q): all leading principal minors > 0 for 1<=q<=8, 0<=a,b<=6: OK")
    print("smallest determinant seen: %s at (a,b,q) = %s" % (sp.N(worst[0], 5), worst[1:]))


if __name__ == '__main__':
    main()
