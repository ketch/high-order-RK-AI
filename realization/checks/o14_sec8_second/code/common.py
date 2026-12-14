"""Common objects for the second check of sec4 (A1 with a central endpoint).

Everything is built from the definitions in writeup/order14/sections/sec4_aa_ranks.tex
(and sec2/sec3 for the pairing and the opening functionals).  No ChatGPT code is used.

Notation (as in the note):
  pairing <p, r> = int_0^1 p(t) r(1-t) dt,  <t^i, t^j> = i! j! / (i+j+1)!
  J = integration from 0.
  fbar: endpoint quintic in units of lambda, fbar_m = 1,
        fbar_{i+1} = (i-5)(i+8-beta) / ((i+1)(i+1-m)) fbar_i   (m <= i < 5)
  physical quintic f_i = lambda^(5-i) fbar_i.
"""
import sympy as sp
from math import factorial

b, lam, t = sp.symbols('beta lambda t')


def fbar(m, beta=b):
    """Coefficients fbar[1..5] (index 0 unused, = 0) as sympy expressions in beta."""
    c = [sp.Integer(0)] * 6
    c[m] = sp.Integer(1)
    for i in range(m, 5):
        c[i + 1] = sp.expand(sp.Rational(1, (i + 1) * (i + 1 - m)) * (i - 5) * (i + 8 - beta) * c[i])
    return c


def fphys(m, beta=b, lm=lam):
    fb = fbar(m, beta)
    return [sp.expand(lm ** (5 - i) * fb[i]) if i >= 1 else sp.Integer(0) for i in range(6)]


def pair_mono(i, j):
    return sp.Rational(factorial(i) * factorial(j), factorial(i + j + 1))


def pair(p, r, var=t):
    """Reflected pairing of two polynomials in var."""
    P = sp.Poly(p, var)
    R = sp.Poly(r, var)
    s = sp.Integer(0)
    for (i,), ci in P.terms():
        for (j,), cj in R.terms():
            s += ci * cj * pair_mono(i, j)
    return sp.expand(s)


def Jop(p, var=t):
    return sp.integrate(p, (var, 0, var))


# the six middle rows (a,d): <t^a J^d f, g> = 0, d >= 1, a+d <= 3
ROWS6 = [(0, 1), (1, 1), (2, 1), (0, 2), (1, 2), (0, 3)]
# the five rows used for P_m
ROWS5 = [(0, 1), (1, 1), (0, 2), (1, 2), (0, 3)]


def moment_matrix(fcoef, rows=ROWS6):
    """Matrix with entries <t^a J^d f, t^j>, j = 1..5, f = sum fcoef[i] t^i."""
    M = []
    for (a, d) in rows:
        row = []
        for j in range(1, 6):
            s = sp.Integer(0)
            for i in range(1, 6):
                if fcoef[i] == 0:
                    continue
                # J^d t^i = i!/(i+d)! t^(i+d); times t^a
                n = i + d + a
                s += fcoef[i] * sp.Rational(factorial(i), factorial(i + d)) * pair_mono(n, j)
            row.append(sp.expand(s))
        M.append(row)
    return sp.Matrix(M)


def Upsilon(z):
    return z ** 3 * (6 * z ** 2 - 15 * z + 10)
