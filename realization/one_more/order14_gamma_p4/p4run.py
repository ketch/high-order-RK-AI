"""Family P4 against every right end, over a field R1 containing one point (y, Y).

  python3 p4run.py exact            all of characteristic 0: R1 = Q(y)(Y) (degree 24; the 24 pairs (y, Y) are
                                    one Galois orbit, so one pair is enough); the candidate planes are the roots
                                    of polynomials over R1 and are handled without factoring (exring).
  python3 p4run.py prime P          the same code over F_p for every one of the 24 pairs (y, Y) in F_p
                                    (P: first prime >= P where both polynomials split), for comparison
                                    with ../order14_proof5/logs/p4.txt.
The three cases of [N5], Section 6 (b = (t-Y) q starts at stage >= 11):
  A'  b_11 = 0: U = <Jb, (t-w)b>, U_7(12) = <Jb, tJb, J^2b, (t-w)b, t(t-w)b, K>, e0 + e1 w + e3 w^2 = 0.
  B1  b_11 != 0, a_{12,11} = 0: U' = <w*, u2>, u2 orthogonal to Jb, tJb, J^2b, dim(U'+tU'+JU') <= 5.
  B2  b_11 != 0, c_12 = c_11 = nu: u2 orthogonal to (t-nu)b, t(t-nu)b, J(t-nu)b, J^2 b, same rank condition.
"""
import sys, time
from fractions import Fraction
from exring import split_eval, QQ, GF, Simple, Ext, ZeroDivisor, rref, rank, null, det, interp, strip, pgcd, pmonic, peval, pderiv, padd, pscale, pmul, pdivmod
from p4lib import *

Q4 = [35, -105, 109, -48, 8]
T0 = time.time()
def log(*a): print('[%7.1fs]' % (time.time() - T0), *a, flush=True)


def deg(f): return len(f) - 1
def polyeval_vec(R, P, x): return [peval(R, p, x) for p in P]


def run_tests(R, U, U7, Up, tag):
    """the three tests and the built-in positive control; returns the verdicts (recorded by the caller)"""
    ws_ok = testP(R, Up)                               # control: the left P4 half itself, seen from the right
    assert ws_ok is True, 'control failed: w* must give a P4 fit from the other side'
    det_ = []
    a = testA(R, Up); b = testB(R, U, U7, det_); p = testP(R, U)
    key = (tag, 'A', str(a), 'B', str(b), 'P', str(p), 'B-branch', ','.join(det_))
    log(tag, 'ring degree', R.degree(), '| testA', a, '| testB', b, det_, '| testP', p, '| control testP(U\') True')
    return key


def record(res, pairs):
    for R, key in pairs: res[key] = res.get(key, 0) + R.degree()


def finish(R, ws, u2, tag):
    W = words(R, ws, u2); r = rank(R, W)
    if r != 5: log(tag, 'EXAMINE: rank of U\'+tU\'+JU\' is', r); return (tag, 'EXAMINE rank', r)
    U = perp(R, W, 7, 6); assert len(U) == 2
    U7 = perp(R, [ws, u2], 6, 7); assert len(U7) == 5
    Up = perp(R, U7, 7, 6); assert len(Up) == 2
    assert rank(R, [pad(R, x, 6) for x in Up + [ws, u2]]) == 2, "U' != <w*, u2>"
    return run_tests(R, U, U7, Up, tag)


def minors_poly(R, rowsfun, d):
    """the 7 maximal minors of the 6x7 matrix rowsfun(x), as polynomials in x of degree <= d (checked at 2 extra points)"""
    vals = [rowsfun(R.c(i)) for i in range(d + 3)]
    out = []
    for s in range(7):
        dv = [det(R, [[r[j] for j in range(7) if j != s] for r in M]) for M in vals]
        P = interp(R, dv[:d + 1])
        assert all(R.iszero(R.sub(peval(R, P, R.c(i)), dv[i])) for i in range(d + 1, d + 3)), 'degree bound wrong'
        out.append(P)
    return out


def sqfree_monic(R, G):
    G = pmonic(R, G); g = pgcd(R, G, pderiv(R, G))
    if len(g) > 1: log('  (not squarefree: removing a factor of degree', deg(g), ')'); G = pmonic(R, pdivmod(R, G, g)[0])
    return G


def one_pair(R1, y, Y, res, cases=('A', 'B1', 'B2'), polys=None):
    D = setup(R1, y, Y); b, ws, K = D['b'], D['ws'], D['K']; R = R1
    Jb = J(R, b); JJb = J(R, Jb)
    # ---------------- case A'
    Q2 = [pad(R, x, 7) for x in (b, T(R, b), T(R, T(R, b)), Jb, T(R, Jb), JJb)]
    assert rank(R, Q2) == 6
    e = null(R, [[Q2[i][j] for i in range(6)] + [R.neg(K[j])] for j in range(7)], 7); assert len(e) == 1; e = e[0]
    assert not R.iszero(e[6]); e = [R.mul(x, R.inv(e[6])) for x in e]
    Qa = strip(R, e[:3]); log("A': quadratic in w of degree", deg(Qa))
    if polys is not None: polys['A'] = Qa
    def caseA(RA, w, L):
        bb = [L(x) for x in b]; Jbb = [L(x) for x in Jb]; be = shift(RA, bb, w)
        U = [pad(RA, Jbb, 6), pad(RA, be, 6)]
        U7r = [pad(RA, x, 7) for x in (Jbb, T(RA, Jbb), J(RA, Jbb), be, T(RA, be), Kvec(RA))]
        U7, pv = rref(RA, U7r); assert len(pv) == 5, "A': U_7(12) does not have dimension 5"
        log("A': J(t-w)b in U_7(12):", in_span(RA, U7, pad(RA, J(RA, be), 7)))
        Up = perp(RA, U7, 7, 6); assert len(Up) == 2
        return run_tests(RA, U, U7, Up, "A'" + ('' if w is not None else ' w=inf'))
    if 'A' not in cases: pass
    elif len(Qa) == 3:
        Qa = sqfree_monic(R, Qa); record(res, split_eval(R, Qa, 'w', lambda RA: caseA(RA, RA.gen, RA.lift), log))
    else:
        record(res, [(R, caseA(R, None, lambda x: x))])
        if len(Qa) == 2: record(res, [(R, caseA(R, R.mul(R.neg(Qa[0]), R.inv(Qa[1])), lambda x: x))])
    # ---------------- case B1: J b in U
    S1 = perp(R, [Jb, T(R, Jb), JJb], 7, 6); assert len(S1) == 3
    S1 = [lin(R, R.one, s, R.neg(R.mul(s[0], R.inv(ws[0]))), ws) for s in S1]
    S1, _ = rref(R, S1); assert len(S1) == 2
    u2f = lambda x: lin(R, R.one, S1[0], x, S1[1])
    Ms = minors_poly(R, lambda x: words(R, ws, u2f(x)), 3)
    G1 = []
    for P in Ms: G1 = pgcd(R, G1, P) if G1 else pmonic(R, P) if P else []
    assert G1, 'B1: every mu'
    log('B1: gcd of the minors has degree', deg(G1))
    if polys is not None: polys['B1'] = G1
    inf_ok = all(R.iszero(det(R, [[r[j] for j in range(7) if j != s] for r in words(R, ws, S1[1])])) for s in range(7))
    log('B1: mu = infinity is a solution:', inf_ok)
    if inf_ok and 'B1' in cases: record(res, [(R, finish(R, ws, S1[1], 'B1 mu=inf'))])
    if len(G1) > 1 and 'B1' in cases:
        G1 = sqfree_monic(R, G1)
        def caseB1(RB):
            L = RB.lift; u2 = lin(RB, RB.one, [L(x) for x in S1[0]], RB.gen, [L(x) for x in S1[1]])
            return finish(RB, [L(x) for x in ws], u2, 'B1')
        record(res, split_eval(R, G1, 'mu', caseB1, log))
    # ---------------- case B2: (t-nu) b in U
    W5 = [[R.c(factorial(i + 1) * factorial(j), factorial(i + j + 2)) for j in range(2, 7)] for i in range(7)]
    def lin2(x):                                       # 4 x 5 matrix of the conditions on u2 = (0, u_2..u_6)
        be = shift(R, b, x)
        return [[sum_(R, [R.mul(pad(R, v, 7)[i], W5[i][j]) for i in range(7)]) for j in range(5)] for v in (be, T(R, be), J(R, be), JJb)]
    def cof(M): return [R.mul(R.c((-1) ** s), det(R, [[r[j] for j in range(5) if j != s] for r in M])) for s in range(5)]
    vals = [cof(lin2(R.c(i))) for i in range(6)]
    C = [interp(R, [v[s] for v in vals[:4]]) for s in range(5)]
    for i in (4, 5): assert all(R.iszero(R.sub(peval(R, C[s], R.c(i)), vals[i][s])) for s in range(5))
    g = []
    for P in C:
        if P: g = pgcd(R, g, P) if g else pmonic(R, P)
    log('B2: content of the cofactor vector has degree', deg(g))
    assert deg(g) >= 0
    if deg(g) > 0: log('B2: EXAMINE content roots'); res[('B2', 'EXAMINE content roots')] = 1
    C = [pdivmod(R, P, g)[0] for P in C]
    def u2n(x): return [R.zero] + [peval(R, P, x) for P in C]
    # check: u2(nu) solves the conditions identically (degree <= 3 in nu, conditions linear: degree <= 4)
    for i in range(7, 12):
        M = lin2(R.c(i)); u = u2n(R.c(i))[1:]
        assert all(R.iszero(sum_(R, [R.mul(r[j], u[j]) for j in range(5)])) for r in M)
    dC = max(deg(P) for P in C)
    Ms = minors_poly(R, lambda x: words(R, ws, u2n(x)), 3 * dC)
    G2 = []
    for P in Ms:
        if P: G2 = pgcd(R, G2, P) if G2 else pmonic(R, P)
    assert G2, 'B2: every nu'
    log('B2: cofactor degree', dC, '; gcd of the minors has degree', deg(G2))
    if polys is not None: polys['B2'] = G2
    # nu = infinity: u2 orthogonal to b, tb, Jb, J^2 b
    Minf = [[sum_(R, [R.mul(pad(R, v, 7)[i], W5[i][j]) for i in range(7)]) for j in range(5)] for v in (b, T(R, b), Jb, JJb)]
    Ninf = null(R, Minf, 5); log('B2: nu = infinity: solution space of dimension', len(Ninf))
    for v in Ninf:
        u = [R.zero] + v
        if all(R.iszero(det(R, [[r[j] for j in range(7) if j != s] for r in words(R, ws, u)])) for s in range(7)):
            if 'B2' not in cases: pass
            elif len(Ninf) == 1: record(res, [(R, finish(R, ws, u, 'B2 nu=inf'))])
            else: log('B2: EXAMINE nu = infinity'); res[('B2', 'EXAMINE inf')] = 1
        else: log('B2: nu = infinity is not a solution')
    parts = []
    if len(G2) > 1 and ('B2' in cases or 'B2g' in cases or 'B2h' in cases):
        # Yun: G2 = g h^2 with g, h squarefree and coprime (checked); run on g h, or on g ('B2g') or h ('B2h') alone
        G2 = pmonic(R, G2); h = pgcd(R, G2, pderiv(R, G2)); gh = pdivmod(R, G2, h)[0] if len(h) > 1 else G2
        g = pdivmod(R, gh, h)[0] if len(h) > 1 else gh
        if len(h) > 1:
            assert not pdivmod(R, gh, h)[1] and len(pgcd(R, g, h)) == 1 and len(pgcd(R, g, pderiv(R, g))) == 1 and len(pgcd(R, h, pderiv(R, h))) == 1
            log('B2: G2 = g h^2 with deg g =', deg(g), ', deg h =', deg(h), '(coprime, squarefree)')
        if 'B2' in cases: parts = [pmonic(R, gh)]
        if 'B2g' in cases: parts.append(pmonic(R, g))
        if 'B2h' in cases: parts.append(pmonic(R, h))
    for G2 in parts:
        def caseB2(RB):
            L = RB.lift; u2 = [RB.zero] + [peval(RB, [L(c) for c in P], RB.gen) for P in C]
            return finish(RB, [L(x) for x in ws], u2, 'B2')
        record(res, split_eval(R, G2, 'nu', caseB2, log))
    return D


def sum_(R, xs):
    s = R.zero
    for x in xs: s = R.add(s, x)
    return s


if __name__ == '__main__':
    mode = sys.argv[1]; res = {}
    if mode == 'exact':
        R0 = Simple(QQ(), [Fraction(x, 8) for x in Q4], 'y')
        R1 = Ext(R0, [Fraction(x, 429) for x in KC], 'Y')
        y = R1.lift(R0.gen); Y = R1.gen
        log('R1 = Q(y)(Y), degree', R1.degree())
        cases = sys.argv[2].split(',') if len(sys.argv) > 2 else ('A', 'B1', 'B2')
        log('cases', cases)
        polys = {}; one_pair(R1, y, Y, res, cases, polys)
        if len(sys.argv) > 3:                         # dump the polynomials over R1 (coefficient tuples of fmpq_poly in y)
            import pickle
            pickle.dump({k_: [[[str(c) for c in a.coeffs()] if hasattr(a, 'coeffs') else None for a in el] for el in P] for k_, P in polys.items()}, open(sys.argv[3], 'wb'))
        tot = 1                                         # degrees over Q count all conjugates, i.e. all 24 pairs
    else:
        from flint import nmod_poly
        from sympy import nextprime
        p = int(sys.argv[2]) - 1
        while True:
            p = nextprime(p); a = nmod_poly(Q4, p); bK = nmod_poly(KC, p)
            if all(g.degree() == 1 and m == 1 for P_ in (a, bK) for g, m in P_.factor()[1]): break
        log('prime', p)
        ya = [int(-g[0] / g[1]) for g, m in a.factor()[1]]; Yb = [int(-g[0] / g[1]) for g, m in bK.factor()[1]]
        R1 = GF(p)
        for y0 in ya:
            for Y0 in Yb: one_pair(R1, R1.c(y0), R1.c(Y0), res)
        tot = 1
    print('\nSUMMARY (number of points over the algebraic closure, all 24 pairs (y, Y))')
    for k_, v in sorted(res.items(), key=str): print(v * tot, k_)
    print('done')
