"""Exact check of the round-8 moving curve C(k, X) (crt.cpp output) at rational points.

Check A of ChatGPT's round 8 (order 14, 24 stages, II-beta / II-beta).

At a rational point (k0, X0) compute, with own code and exact rational arithmetic,
    raw(k0, X0) = Res_D(E, Res_c(P, Q))      (homogeneous degrees 3, 57 in D and 6, 7 in c)
where P = V * row1, Q = u V * row2 are the two original scalar rows (as in the round-7 check A
re-implementation origeq.py: Pr = sum_i f_i/((i+1)(i+2)) - theta,
Qr = D (c T Jf(1) + (s-2) theta + z f_1/56) - 2 T theta - (2(s-3)+beta) n_1, z = 1 - cT),
cleared by V = 2 D t and u (t, s, beta, u the cofactors, T = t/u).  The inverse moment matrix and the
row coefficients are computed here from the definition B(p,q) = int_0^1 p(t) q(1-t) dt.
Then compare raw with prod(forced_i^m_i) * C(k0, X0) for the seven forced factors read from the
input file (orders 82, 82, 50, 7, 7, 19, 3).  The ratio must be one nonzero rational constant.

usage: python3 curve_point.py IIB_INPUT CURVEQ
"""
import sys
from fractions import Fraction as Fr
from math import factorial
import flint
import sympy as sp

def read_input(path):
    tok = open(path).read().split()
    pos = 0
    polys = []
    for _ in range(30):
        n = int(tok[pos]); pos += 1
        terms = []
        for _ in range(n):
            i, j, a, b = (int(x) for x in tok[pos:pos + 4]); pos += 4
            terms.append((i, j, Fr(a, b)))
        polys.append(terms)
    inv = [[Fr(int(tok[pos + 2 * (6 * r + c)]), int(tok[pos + 2 * (6 * r + c) + 1])) for c in range(6)] for r in range(6)]
    pos += 72
    assert pos == len(tok)
    return polys, inv

def ev(terms, k, X):
    return sum((c * k**i * X**j for i, j, c in terms), Fr(0))

def main():
    polys, inv_file = read_input(sys.argv[1])
    # own inverse moment matrix: m_j(f) = B(Jf, t^j), B(p, q) = int_0^1 p(t) q(1-t) dt;
    # for f = t^I: J t^I = t^(I+1)/(I+1), so B(J t^I, t^J) = I! J!/(I+J+2)!  (I, J = 1..6)
    Bdef = sp.Matrix(6, 6, lambda jj, ii: sp.Rational(factorial(ii + 1) * factorial(jj + 1), factorial(ii + jj + 4)))
    Iown = Bdef.inv()      # f = Iown * m
    for r in range(6):
        for c in range(6):
            assert Fr(int(Iown[r, c].p), int(Iown[r, c].q)) == inv_file[r][c], 'inverse moment matrix'
    # row coefficients: sum f_i/((i+1)(i+2)), Jf(1) = sum f_i/(i+1), f_1
    A = [sum(Iown[i, j] / ((i + 2) * (i + 3)) for i in range(6)) for j in range(6)]
    Jc = [sum(Iown[i, j] / (i + 2) for i in range(6)) for j in range(6)]
    b1 = [Iown[0, j] / 56 for j in range(6)]
    A = [Fr(int(x.p), int(x.q)) for x in A]; Jc = [Fr(int(x.p), int(x.q)) for x in Jc]; b1 = [Fr(int(x.p), int(x.q)) for x in b1]
    print('A', [str(x) for x in A])
    print('Jf(1)-f1/56', [str(x - y) for x, y in zip(Jc, b1)])
    print('f1/56', [str(x) for x in b1])

    vals = [int(x) for x in open(sys.argv[2]).read().split()]
    assert len(vals) == 325 * 421
    Ccoef = [vals[421 * i:421 * (i + 1)] for i in range(325)]   # row X^i, column k^j
    exps = [82, 82, 50, 7, 7, 19, 3]
    # identify the first three forced factors
    kk, XX = sp.symbols('k X')
    def sym(terms):
        return sp.expand(sum(sp.Rational(c.numerator, c.denominator) * kk**i * XX**j for i, j, c in terms))
    g = [sym(polys[23 + i]) for i in range(7)]
    delta = 6*kk*XX**2 - 15*kk*XX + 10*kk - 4*XX**3 + 9*XX**2 - 5*XX
    print('forced 0..2:', g[0], '|', g[1], '|', sp.factor(g[2]), ' delta ratio', sp.simplify(g[2] / delta))
    print('forced degrees (k, X):', [(sp.degree(x, kk), sp.degree(x, XX)) for x in g])

    ratios = []
    for (k0, X0) in [(Fr(7, 3), Fr(11, 5)), (Fr(-5, 2), Fr(13, 7)), (Fr(17, 4), Fr(-3, 11))]:
        e = [ev(polys[i], k0, X0) for i in range(23)]
        Ep = [e[0], e[1], e[2], e[3]]
        cof = lambda lo, n: [e[lo + i] for i in range(n)]
        tq, sq, bq, uq = cof(4, 3), cof(7, 3), cof(10, 4), cof(14, 3)
        n = [None] + e[17:23]

        def rows_at(D):
            pv = lambda co: sum((c * D**i for i, c in enumerate(co)), Fr(0))
            t, s, be, u = pv(tq), pv(sq), pv(bq), pv(uq)
            V = 2 * D * t
            N0 = 2 * (3 * (D * u + t) - D * s) * n[1] + (be - 3 * (4 * u - s)) * n[2]
            # P(c) = V sum_j A_j n_j c^j - N0
            P = [-N0] + [V * A[j - 1] * n[j] for j in range(1, 7)]
            # Q = u V Qr
            Q = [Fr(0)] * 8
            Q[0] = (D * (s - 2 * u) - 2 * t) * N0 - (2 * (s - 3 * u) + be) * V * n[1]
            for j in range(1, 7):
                Q[j] += D * u * b1[j - 1] * V * n[j]
                Q[j + 1] += D * t * (Jc[j - 1] - b1[j - 1]) * V * n[j]
            return P, Q

        # R(D) = Res_c(P, Q) by interpolation at 80 integer D values (degree <= 57)
        Ds, Rs = [], []
        Dv = 1
        while len(Ds) < 80:
            P, Q = rows_at(Fr(Dv))
            Pp = flint.fmpq_poly([flint.fmpq(x.numerator, x.denominator) for x in P])
            Qp = flint.fmpq_poly([flint.fmpq(x.numerator, x.denominator) for x in Q])
            if Pp.degree() == 6 and Qp.degree() == 7:
                Ds.append(Dv); Rs.append(Pp.resultant(Qp))
            Dv += 1
        # Lagrange interpolation over Q via sympy, then check the extra points
        DD = sp.Symbol('D')
        Rpoly = sp.interpolate([(d, sp.Rational(int(r.p), int(r.q))) for d, r in zip(Ds[:58], Rs[:58])], DD)
        Rpoly = sp.Poly(Rpoly, DD)
        for d, r in zip(Ds[58:], Rs[58:]):
            assert Rpoly.eval(d) == sp.Rational(int(r.p), int(r.q)), 'R degree > 57'
        degR = Rpoly.degree()
        Rf = flint.fmpq_poly([flint.fmpq(int(c.p), int(c.q)) for c in reversed(Rpoly.all_coeffs())])
        Ef = flint.fmpq_poly([flint.fmpq(x.numerator, x.denominator) for x in Ep])
        assert Ef.degree() == 3
        e3 = flint.fmpq(Ep[3].numerator, Ep[3].denominator)
        raw = Ef.resultant(Rf) * e3 ** (57 - degR)
        forced = Fr(1)
        for i in range(7):
            forced *= ev(polys[23 + i], k0, X0) ** exps[i]
        Cval = sum(Ccoef[i][j] * X0**i * k0**j for i in range(325) for j in range(421) if Ccoef[i][j])
        assert Cval != 0 and forced != 0
        rawF = Fr(int(raw.p), int(raw.q))
        ratio = rawF / (forced * Cval)
        print('point k=%s X=%s: deg_D R = %d, raw != 0: %s, ratio bits num/den %d/%d' %
              (k0, X0, degR, rawF != 0, abs(ratio.numerator).bit_length(), ratio.denominator.bit_length()))
        ratios.append(ratio)
    print('ratio constant across points:', all(r == ratios[0] for r in ratios))
    print('ratio =', ratios[0])
    assert all(r == ratios[0] for r in ratios)

main()
