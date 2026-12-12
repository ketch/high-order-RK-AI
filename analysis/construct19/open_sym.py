"""Constructor: symbolic opening (rows 2..8) and the opening relations row-9 (P(1/2)=0), COL1, COL2.
Notation as in linsys.py. Checks the degree of the relations in each opening variable."""
import sympy as sp
c2, c3, c5, c6, c7, c8, a65, a87 = sp.symbols("c2 c3 c5 c6 c7 c8 a65 a87")
c9 = sp.Rational(1, 2)
def opening(c2, c3, c5, c6, c7, c8, a65, a87):
    c4 = sp.Rational(3, 2) * c3
    c = [0, c2, c3, c4, c5, c6, c7, c8]
    A = [[0] * 8 for _ in range(8)]
    A[1][0] = c2
    A[2][1] = c3**2 / (2 * c2); A[2][0] = c3 - A[2][1]
    A[3][2] = c4**2 / (2 * c3); A[3][0] = c4 - A[3][2]
    x = sp.Matrix([[c3, c4], [c3**2, c4**2]]).LUsolve(sp.Matrix([c5**2 / 2, c5**3 / 3]))
    A[4][2], A[4][3] = x; A[4][0] = c5 - x[0] - x[1]
    A[5][4] = a65
    x = sp.Matrix([[c3, c4], [c3**2, c4**2]]).LUsolve(sp.Matrix([c6**2 / 2 - a65 * c5, c6**3 / 3 - a65 * c5**2]))
    A[5][2], A[5][3] = x; A[5][0] = c6 - x[0] - x[1] - a65
    M = sp.Matrix([[c[j]**(k - 1) for j in (3, 4, 5)] for k in (2, 3, 4)])
    x = M.LUsolve(sp.Matrix([c7**k / k for k in (2, 3, 4)]))
    A[6][3], A[6][4], A[6][5] = x; A[6][0] = c7 - sum(x)
    A[7][6] = a87
    x = M.LUsolve(sp.Matrix([c8**k / k - a87 * c7**(k - 1) for k in (2, 3, 4)]))
    A[7][3], A[7][4], A[7][5] = x; A[7][0] = c8 - sum(x) - a87
    return A, c
def rels(vals):
    A, c = opening(*vals)
    q = lambda k: [sum(A[i][j] * c[j]**(k - 1) for j in range(i)) - c[i]**k / k for i in range(8)]
    q3, q4, q5 = q(3), q(4), q(5)
    Aq3 = [sum(A[i][j] * q3[j] for j in range(i)) for i in range(8)]
    AAq3 = [sum(A[i][j] * Aq3[j] for j in range(i)) for i in range(8)]
    Aq4 = [sum(A[i][j] * q4[j] for j in range(i)) for i in range(8)]
    X = [q4[j] for j in (3, 4, 5)]; Y = [A[j][2] for j in (3, 4, 5)]
    v = [X[1]*Y[2]-X[2]*Y[1], X[2]*Y[0]-X[0]*Y[2], X[0]*Y[1]-X[1]*Y[0]]
    N = sp.Matrix([[sum(v[k]*c[3+k]**m for k in range(3)), c[6]**m, c[7]**m, c9**(m+1)/(m+1)] for m in range(1, 5)])
    col1 = q5[6]*Aq4[7] - q5[7]*Aq4[6]
    col2 = q5[6]*AAq3[7] - q5[7]*AAq3[6]
    return N.det(), col1, col2, v, (q5[6], q5[7])
if __name__ == "__main__":
    import sys
    sys.path.insert(0, "../certify19")
    import mpmath as mp
    from spaces import load
    mp.mp.dps = 30
    A, b = load("../certify19/points/lob19_k7050_struct110.txt")  # lob19_k7050_struct110.txt removed 2026-12-12; see realization/cleanup/METHODS.md
    cc = [sum(r) for r in A]
    pt = {"c2": cc[1], "c3": cc[2], "c5": cc[4], "c6": cc[5], "c7": cc[6], "c8": cc[7], "a65": A[5][4], "a87": A[7][6]}
    # symbolic in c3, c8 only; others numeric (as exact rationals close to the point) for factor identification
    R = lambda x: sp.Rational(str(mp.nstr(x, 25)))
    vals = [R(pt["c2"]), c3, R(pt["c5"]), R(pt["c6"]), R(pt["c7"]), c8, a65, a87]
    r9, col1, col2, v, u = rels(vals)
    r9n = sp.numer(sp.together(r9))
    a65s = sp.solve(r9n, a65)[0]
    c1n = sp.numer(sp.together(col1))
    a87s = sp.solve(c1n, a87)[0]
    c2e = sp.numer(sp.together(col2.subs(a87, a87s).subs(a65, a65s)))
    fl = sp.factor_list(sp.Poly(c2e, c3, c8))
    for f, m in fl[1]:
        val = f.as_expr().subs({c3: R(pt["c3"]), c8: R(pt["c8"])})
        print("factor degrees (c3, c8):", f.degree(c3), f.degree(c8), "mult", m, "value at point:", sp.N(val, 5), " scale:", sp.N(max(abs(t) for t in f.coeffs()), 3))
