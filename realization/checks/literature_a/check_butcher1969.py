"""Item 4: Butcher 1969, "The effective order of Runge-Kutta methods", pp. 135-138.
Butcher's convention: method a has entries a_ij, i = 0..s, j = 0..s-1; row s holds the weights.
Checks: (i) the two-parameter family of p. 137 (symbolic lambda, mu) satisfies the four
'restricted' conditions of p. 135 and theta_1 = 1, theta_2 = 1/4 (not 1/2), theta_4 = 1/15;
(ii) the example lambda = 1/5, mu = 1/2 has classical order exactly 4, and its theta values;
(iii) the starting and finishing methods b, c of p. 138 have classical order 3 (Butcher's statement)."""
import sympy as sp
from fractions import Fraction as F
from rktrees import order_report

lam, mu = sp.symbols("lambda mu")
R = sp.Rational


def family(l, m):
    a = sp.zeros(6, 5)
    a[1, 0] = l
    a[2, 0] = R(2, 5) - R(2, 25) / l
    a[2, 1] = R(2, 25) / l
    a[3, 0] = m * (14 - 25 * m) / 4 + m * (2 * m - 1) / l
    a[3, 1] = m * (1 - 2 * m) / l
    a[3, 2] = 5 * m * (5 * m - 2) / 4
    a[4, 0] = (28 * m**2 - 23 * m + 6) / (4 * m * (7 - 8 * m)) + (1 - 2 * m) / (l * (7 - 8 * m))
    a[4, 1] = (2 * m - 1) / (l * (7 - 8 * m))
    a[4, 2] = -15 * (20 * m**2 - 25 * m + 8) / (4 * (7 - 8 * m) * (5 * m - 2))
    a[4, 3] = 3 * (1 - m) / (m * (5 * m - 2) * (7 - 8 * m))
    a[5, 0] = (1 + 2 * m) / (24 * m)
    a[5, 1] = 0
    a[5, 2] = 125 * (2 * m - 1) / (75 * (5 * m - 2))
    a[5, 3] = 1 / (12 * m * (1 - m) * (5 * m - 2))
    a[5, 4] = (7 - 8 * m) / (36 * (1 - m))
    return a


def analyze(a, label):
    s = 5
    c = [sp.simplify(sum(a[i, j] for j in range(s))) for i in range(s + 1)]  # c[s] = theta_1
    simp = lambda e: sp.simplify(sp.together(e))
    out = {}
    out["a_s1 = 0"] = simp(a[s, 1])
    out["stage order 2, i != 1 (residuals)"] = [simp(sum(a[i, j] * c[j] for j in range(s)) - c[i] ** 2 / 2)
                                               for i in range(s + 1) if i != 1]
    out["D-type, j = 0..s-1 (residuals)"] = [simp(sum(a[s, i] * a[i, j] for i in range(s)) - a[s, j] * (c[s] - c[j]))
                                            for j in range(s)]
    out["sum a_si a_ij a_j1 (should be 0)"] = simp(sum(a[s, i] * a[i, j] * a[j, 1] for i in range(s) for j in range(s)))
    th1 = c[s]
    th2 = simp(sum(a[s, i] * c[i] ** 3 for i in range(s)))
    th3 = simp(sum(a[s, i] * c[i] ** 4 for i in range(s)))
    Ac2 = [sum(a[i, k] * c[k] ** 2 for k in range(s)) for i in range(s)]
    th4 = simp(sum(a[s, i] * c[i] * Ac2[i] for i in range(s)))
    out["theta"] = (th1, th2, th3, th4)
    print(f"== {label} ==")
    for k, v in out.items():
        print(f"  {k}: {v}")
    return out


analyze(family(lam, mu), "family of p. 137 as printed, symbolic lambda, mu")
ex = family(R(1, 5), R(1, 2))
print("example lambda=1/5, mu=1/2, nonzero entries:",
      {f"a{i}{j}": ex[i, j] for i in range(6) for j in range(5) if ex[i, j] != 0})
analyze(ex, "example lambda = 1/5, mu = 1/2")


def to_rk(a, s):
    A = [[F(str(a[i][j])) if j < i else F(0) for j in range(s)] for i in range(s)]
    b = [F(str(a[s][j])) for j in range(s)]
    return A, b


Aex = [[ex[i, j] for j in range(5)] for i in range(6)]
A, b = to_rk(Aex, 5)
rep, p = order_report(A, b, 5)
print("example: (order n, #trees, #satisfied) =", rep, " classical order:", p)
print("example nodes c =", [str(sum(r)) for r in A])

# starting and finishing methods, p. 138 (alpha = 1/3200, beta = -1/600)
bm = [[0] * 5 for _ in range(6)]
bm[1][0] = R(1, 5); bm[2][1] = R(2, 5); bm[3][0] = R(75, 64); bm[3][1] = R(-9, 4); bm[3][2] = R(117, 64)
bm[4][0] = R(-37, 36); bm[4][1] = R(7, 3); bm[4][2] = R(-3, 4); bm[4][3] = R(4, 9)
bm[5][0] = R(19, 144); bm[5][2] = R(25, 48); bm[5][3] = R(2, 9); bm[5][4] = R(1, 8)
cm = [[0] * 5 for _ in range(6)]
cm[1][0] = R(1, 5); cm[2][1] = R(2, 5); cm[3][0] = R(161, 192); cm[3][1] = R(-19, 12); cm[3][2] = R(287, 192)
cm[4][0] = R(-27, 28); cm[4][1] = R(19, 7); cm[4][2] = R(-291, 196); cm[4][3] = R(36, 49)
cm[5][0] = R(7, 48); cm[5][2] = R(475, 1008); cm[5][3] = R(2, 7); cm[5][4] = R(7, 72)
for name, m in (("starting method b", bm), ("finishing method c", cm)):
    A, bb = to_rk(m, 5)
    rep, p = order_report(A, bb, 5)
    print(f"{name}: (order n, #trees, #satisfied) =", rep, " classical order:", p,
          " weights sum =", sum(bb))
    mm = sp.Matrix(m)
    analyze(mm, name)
