"""[X] For m = 1, 2: the 5x5 minor of the six middle rows without row (0,1), i.e. rows
(1,1),(2,1),(0,2),(1,2),(0,3), vanishes identically in (beta, lambda).  Its entries are polynomials of
degree <= 4 in beta (fbar_i) and <= 4 in lambda, so the minor has degree <= 20 in each variable; vanishing
on a 21 x 21 grid of integers proves it is zero.  Hence the six rows have rank <= 4 wherever P_m = 0
(the minor with (0,1) is const lambda^6 (fbar_5 factors) P_m), and exactly 4 where some 4x4 minor is nonzero."""
from fractions import Fraction as Fr
from math import factorial as F
import sympy as sp

def fbar(m, beta):
    c = [Fr(0)] * 6; c[m] = Fr(1)
    for i in range(m, 5):
        c[i + 1] = c[i] * (i - 5) * (i + 8 - beta) / ((i + 1) * (i + 1 - m))
    return c

def rows(m, beta, lam):
    fb = fbar(m, beta)
    f = [Fr(0)] + [Fr(lam) ** (5 - i) * fb[i] for i in range(1, 6)]
    out = []
    for (a, d) in [(1, 1), (2, 1), (0, 2), (1, 2), (0, 3)]:
        out.append([sum(f[i] * Fr(F(i), F(i + d)) * Fr(F(i + d + a) * F(j), F(i + d + a + j + 1)) for i in range(1, 6)) for j in range(1, 6)])
    return out

for m in (1, 2):
    nz = 0
    for beta in range(-10, 11):
        for lam in range(-10, 11):
            if sp.Matrix(rows(m, beta, lam)).det() != 0:
                nz += 1
    print('m = %d: minor without row (0,1) nonzero at %d of 441 grid points' % (m, nz))
