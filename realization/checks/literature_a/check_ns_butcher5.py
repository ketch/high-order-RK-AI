"""Item 1: the six-stage order-5 two-processor example of Norsett-Simonsen 1989 (p. 109) and
Iserles-Norsett 1990 (p. 470). Tableau read from the page image of Norsett-Simonsen p. 109."""
import sympy as sp
from fractions import Fraction as F
from rktrees import trees, gamma, order_report, levels

R = sp.Rational


def tableau(a51, a52):
    A = [[0] * 6 for _ in range(6)]
    A[1][0] = R(1, 8)
    A[2][0], A[2][1] = 0, R(1, 4)
    A[3][0], A[3][1], A[3][2] = R(-1, 2), 1, 0
    A[4][0], A[4][1], A[4][2], A[4][3] = a51, a52, R(3, 4), R(9, 16)
    A[5][0], A[5][1], A[5][2], A[5][3], A[5][4] = R(-17, 7), 4, 0, R(-12, 7), R(8, 7)
    b = [R(7, 90), 0, R(32, 90), R(12, 90), R(32, 90), R(7, 90)]
    return A, b


def to_frac(M):
    return [[F(int(sp.fraction(x)[0]), int(sp.fraction(x)[1])) for x in row] for row in M]


def g_sym(A, t):
    s = len(A)
    v = [sp.Integer(1)] * s
    for ch in t:
        gc = g_sym(A, ch)
        Agc = [sum(A[i][j] * gc[j] for j in range(s)) for i in range(s)]
        v = [sp.expand(v[i] * Agc[i]) for i in range(s)]
    return v


def conds(A, b, n):
    return [(t, sp.expand(sum(b[i] * g_sym(A, t)[i] for i in range(len(b))) - R(1, gamma(t))))
            for t in trees(n)]


print("== printed tableau (a51 = 21/16, a52 = -15/8) ==")
A, b = tableau(R(21, 16), R(-15, 8))
print("row sums c =", [sum(r) for r in A])
for n in range(1, 6):
    for t, r in conds(A, b, n):
        if r != 0:
            print(f"  order {n} tree {t}: b.Phi - 1/gamma = {r}  (b.Phi = {r + R(1, gamma(t))}, 1/gamma = {R(1, gamma(t))})")

print("== solve order <= 5 conditions for (a51, a52), all other printed entries fixed ==")
x, y = sp.symbols("x y")
A, b = tableau(x, y)
eqs = [r for n in range(1, 6) for t, r in conds(A, b, n)]
eqs = [e for e in eqs if e != 0]
G = sp.groebner(eqs, x, y, order="lex")
print("Groebner basis:", G.exprs)
print("solutions:", sp.solve(eqs, [x, y], dict=True))

print("== corrected tableau (a51 = 15/16, a52 = -3/2) ==")
A, b = tableau(R(15, 16), R(-3, 2))
print("row sums c =", [sum(r) for r in A])
Af = to_frac(A)
bf = [F(int(sp.fraction(v)[0]), int(sp.fraction(v)[1])) for v in b]
rep, p = order_report(Af, bf, 6)
print("(order n, #trees, #satisfied):", rep, " classical order:", p)
print("levels (stage 1 = level 0):", levels(Af), " depth:", max(levels(Af)) + 1)
Ap, bp = tableau(R(21, 16), R(-15, 8))
print("printed tableau report:", order_report(to_frac(Ap), bf, 5))
