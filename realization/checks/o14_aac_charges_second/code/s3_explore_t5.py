"""Step 3a. Local structure of Z at (lambda_0, f, g) = (1/2, t^5, g*), exact over Q.

Prints: the kernel of the eight equations in g at f = t^5 as a function of lambda_0 (symbolic), the point g*, and
the rank of the Jacobian of the eight equations in the affine chart f_5 = 1, g_1 = 1 at lambda_0 = 1/2.
"""
import sys
import itertools
import sympy as sp
from fractions import Fraction as Fr
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import core
import linalg

l = sp.Symbol("l")
zero = sp.Integer(0)


def main():
    out = []
    gs = sp.symbols("g1:6")
    t5 = [0, 0, 0, 0, sp.Integer(1)]
    E = core.eight_forms(l, t5, list(gs), zero)
    M = sp.Matrix([[sp.expand(sp.diff(e, gj)) for gj in gs] for e in E])
    out.append("8x5 system in g at f = t^5:")
    out.append(str(M))
    ns = M.nullspace()
    out.append(f"kernel over Q(l): {[list(sp.simplify(v.T / v[0])) for v in ns]}")
    for R in itertools.combinations(range(8), 4):
        pass
    # 4x4 minors gcd: where does the kernel jump?
    g = sp.Integer(0)
    for R in itertools.combinations(range(8), 4):
        for C in itertools.combinations(range(5), 4):
            d = sp.expand(M.extract(list(R), list(C)).det())
            g = sp.gcd(g, d)
    out.append(f"gcd of 4x4 minors at f = t^5: {sp.factor(g)}")
    gstar = [sp.Rational(c) for c in [1, -22, 132, -286, Fr(1001, 5)]]
    out.append(f"M(l) g_11 = {list(sp.simplify(M * sp.Matrix(gstar)))}")

    # Jacobian at (1/2, t^5, f_11) in the chart f_5 = 1, g_1 = 1
    lam = Fr(1, 2)
    gst = [Fr(1), Fr(-22), Fr(132), Fr(-286), Fr(1001, 5)]
    f0 = [Fr(0)] * 4 + [Fr(1)]
    cols = []
    for i in range(4):
        e = [Fr(0)] * 5
        e[i] = Fr(1)
        cols.append(core.eight_forms(lam, e, gst, Fr(0)))
    for j in range(1, 5):
        e = [Fr(0)] * 5
        e[j] = Fr(1)
        cols.append(core.eight_forms(lam, f0, e, Fr(0)))
    Jm = [[cols[c][k] for c in range(8)] for k in range(8)]
    out.append(f"rank of the 8x8 Jacobian at lambda_0 = 1/2: {linalg.rank(Jm)}")
    for lam2 in [Fr(1, 3), Fr(2, 5), Fr(3, 7)]:
        cols2 = []
        for i in range(4):
            e = [Fr(0)] * 5
            e[i] = Fr(1)
            cols2.append(core.eight_forms(lam2, e, gst, Fr(0)))
        for j in range(1, 5):
            e = [Fr(0)] * 5
            e[j] = Fr(1)
            cols2.append(core.eight_forms(lam2, f0, e, Fr(0)))
        Jm2 = [[cols2[c][k] for c in range(8)] for k in range(8)]
        out.append(f"  (comparison) rank at lambda_0 = {lam2}: {linalg.rank(Jm2)}")
    # symbolic determinant of the Jacobian in l
    colsS = []
    for i in range(4):
        e = [0] * 5
        e[i] = 1
        colsS.append(core.eight_forms(l, e, gstar, zero))
    for j in range(1, 5):
        e = [0] * 5
        e[j] = 1
        colsS.append(core.eight_forms(l, [0, 0, 0, 0, 1], e, zero))
    JS = sp.Matrix([[sp.expand(colsS[c][k]) for c in range(8)] for k in range(8)])
    out.append(f"det of the Jacobian along the section (f, g) = (t^5, g_11), as a function of l: {sp.factor(JS.det())}")
    print("\n".join(out))


if __name__ == "__main__":
    main()
