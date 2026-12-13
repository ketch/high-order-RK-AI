"""Library for the exact check of README Section 8, valuation two, endpoint end II-beta F4, a_{11,10} = 0.

Written from the formulas of cgpt/order14-24/README.md (Secs. 3, 6, 8); it imports no other program.

Conventions.
  B(t^i, t^j) = i! j! / (i+j+1)!   (polynomial pairing, README Sec. 1)
  J = integration from 0.
  Endpoint-end shape, valuation m = 2:  F_2 = 1, F_{i+1} = (i-5)(i+8-b) / ((i+1)(i+1-m)) F_i  (i = 2,3,4).
  Physical endpoint quintic f(t) = sum_i k^(5-i) F_i t^i  (k = physical nonzero central node).
  Partner g(t) = sum_{i=1}^5 g_i t^i (opposite end), normalized g_1 = 1 (g_1 != 0, README Secs. 6-7).
  Six middle zero moments: B(t^a J^d f, g) = 0 for (a,d) in ROWS.
  Left stage-nine row N(u) = B(J^2 g, u); n_j = N(t^j) = sum_i g_i i! j! / (i+j+3)!.
  Opening II, physical nodes c = c_4 = c_5, Y = c_6, X = c_8 = c_9:
    N7(u) = c^5 u(Y) - Y^3 (6Y^2 - 15Yc + 10c^2) u(c)   (stage-seven row, up to scale)
    II-beta:  N((t-X) t^j) = lam N7(t^j), j = 1..5;   N(J^2 q) = 0, q = t (t-c)(t-c/2)(t-Y).
"""
from math import factorial as fa
import sympy as S

b, k, c, Y, X, lam, t = S.symbols('b k c Y X lam t')
nu = S.Symbol('nu')
G = S.symbols('g1:6')          # g1..g5
NS = S.symbols('n1:7')         # n1..n6 as free symbols
ROWS = ((0, 1), (1, 1), (2, 1), (0, 2), (1, 2), (0, 3))
M_EXP = 2


def Fcoef(m=M_EXP):
    F = [S.Integer(0)] * 6
    F[m] = S.Integer(1)
    for i in range(m, 5):
        F[i + 1] = S.expand(S.Rational(1, (i + 1) * (i + 1 - m)) * (i - 5) * (i + 8 - b) * F[i])
    return F


def fphys(m=M_EXP):
    return [S.expand(k**(5 - i) * a) for i, a in enumerate(Fcoef(m))]


def Bmono(p, q):
    return S.Rational(fa(p) * fa(q), fa(p + q + 1))


def middle_matrix(m=M_EXP):
    """6 x 5 matrix: row (a,d), column j = 1..5: B(t^a J^d f, t^j)."""
    f = fphys(m)
    rows = []
    for a, d in ROWS:
        row = []
        for j in range(1, 6):
            s = 0
            for i, fi in enumerate(f):
                if fi != 0:
                    s += fi * S.Rational(fa(i), fa(i + d)) * Bmono(i + d + a, j)
            row.append(S.expand(s))
        rows.append(row)
    return S.Matrix(rows)


def Nmat():
    """6 x 5 rational matrix with n_j = sum_i Nmat[j-1, i-1] g_i (j = 1..6, i = 1..5)."""
    return S.Matrix(6, 5, lambda j, i: S.Rational(fa(i + 1) * fa(j + 1), fa(i + j + 5)))


def N7(j, cc=c, YY=Y):
    return cc**5 * YY**j - YY**3 * (6 * YY**2 - 15 * YY * cc + 10 * cc**2) * cc**j


def E12_in_n(n, cc=c, YY=Y):
    """120 N(J^2 q) in terms of n = (n1..n6)."""
    return 4 * n[5] - (9 * cc + 6 * YY) * n[4] + (5 * cc**2 + 15 * cc * YY) * n[3] - 10 * cc**2 * YY * n[2]


def E13(m=M_EXP):
    """N7(f) / (c Y (Y - c)) as a polynomial."""
    f = fphys(m)
    fp = lambda z: sum(fi * z**i for i, fi in enumerate(f))
    num = S.expand(c**5 * fp(Y) - Y**3 * (6 * Y**2 - 15 * Y * c + 10 * c**2) * fp(c))
    q, r = S.div(S.Poly(num, c, Y, k, b), S.Poly(S.expand(c * Y * (Y - c)), c, Y, k, b))
    assert r.is_zero
    return q.as_expr()


def full_system(m=M_EXP, with_E13=True):
    """The direct system (g_1 = 1): middle rows, five stage-nine equations, E12, [E13]."""
    g = (S.Integer(1),) + G[1:]
    Mm = middle_matrix(m)
    eqs = [S.expand(sum(Mm[r, j] * g[j] for j in range(5))) for r in range(6)]
    Nm = Nmat()
    n = [S.expand(sum(Nm[j, i] * g[i] for i in range(5))) for j in range(6)]
    for j in range(1, 6):
        eqs.append(S.expand(n[j] - X * n[j - 1] - lam * N7(j)))
    eqs.append(S.expand(E12_in_n(n)))
    if with_E13:
        eqs.append(S.expand(E13(m)))
    return eqs
