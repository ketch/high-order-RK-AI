"""Family P4 ([N5] = ../order14_proof5/NOTES.md, Sections 5, 6) and the necessary conditions for a right end
(testA, testB, testP), written for any ring of exring.py.  Own implementation from the text of [N5] and of
[N3] (../order14_proof3/NOTES.md, Section 2, Lemmas 1 and 2); compared with ../order14_proof5/p4.py, ends.py.

Polynomials in t without constant term are lists v = [v_1, v_2, ...] (v_i = coefficient of t^i).
J = integral from 0, T = multiplication by t, B(t^i, t^j) = i! j!/(i+j+1)! (B(f,g) = int_0^1 f(1-t) g(t) dt).
Every function returns verdicts that hold at every point of the finite set described by the ring (see exring)."""
from math import factorial
from exring import ZeroDivisor, split_eval, rref, rank, null, det, interp, strip, pgcd, pmonic, peval, pderiv, pscale, padd, pmul

KC = [1, -27, 225, -825, 1485, -1287, 429]          # K = t - 27 t^2 + ... + 429 t^7


def J(R, v): return [R.zero] + [R.mul(x, R.c(1, i + 2)) for i, x in enumerate(v)]
def T(R, v): return [R.zero] + list(v)
def lin(R, a, v, b, w):
    n = max(len(v), len(w)); v = list(v) + [R.zero] * (n - len(v)); w = list(w) + [R.zero] * (n - len(w))
    return [R.add(R.mul(a, x), R.mul(b, y)) for x, y in zip(v, w)]
def pad(R, v, n):
    assert all(R.iszero(x) for x in v[n:]), 'degree too high'
    return (list(v) + [R.zero] * n)[:n]
def shift(R, v, w):                                  # (t - w) v ; w = None means infinity: v itself
    return v if w is None else lin(R, R.one, T(R, v), R.neg(w), v)
def iszero(R, v): return all(R.iszero(x) for x in v)
def perp(R, M, m, n):
    """basis of {g in V_n : B(f, g) = 0 for all f in M}, M in V_m"""
    G = [[R.c(factorial(i) * factorial(j), factorial(i + j + 1)) for j in range(1, n + 1)] for i in range(1, m + 1)]
    rows = []
    for f in M:
        f = pad(R, f, m); r = []
        for j in range(n):
            s = R.zero
            for i in range(m):
                if not R.iszero(f[i]): s = R.add(s, R.mul(f[i], G[i][j]))
            r.append(s)
        rows.append(r)
    return null(R, rows, n)
def Kvec(R): return [R.c(x) for x in KC]
def words(R, a, b): return [pad(R, x, 7) for v in (a, b) for x in (v, T(R, v), J(R, v))]
def in_span(R, B, v):                                 # v in span of the rows B (B in rref with unit pivots)
    Rr, pv = rref(R, B); r = list(v)
    for i, j in enumerate(pv):
        c = r[j]
        if not R.iszero(c): r = [R.sub(x, R.mul(c, y)) for x, y in zip(r, Rr[i])]
    return iszero(R, r)


# ------------------------------------------------------------------ the left half (family P4)
def setup(R, y, Y):
    """data of a left P4 half at (y, Y): k, c, q, b, w* (= ws).  All facts used are asserted."""
    c = R.mul(Y, R.inv(y))
    y2 = R.mul(y, y); y3 = R.mul(y2, y); y4 = R.mul(y3, y); y5 = R.mul(y4, y)
    k = R.mul(R.c(-1, 7), R.add(R.add(R.mul(R.c(8), y3), R.mul(R.c(-36), y2)), R.add(R.mul(R.c(49), y), R.c(-21))))
    k70 = R.mul(R.c(1, 70), R.add(R.add(R.mul(R.c(-24), y5), R.mul(R.c(96), y4)), R.add(R.add(R.mul(R.c(-119), y3), R.mul(R.c(21), y2)), R.mul(R.c(35), y))))
    assert R.iszero(R.sub(k, k70)), 'the two formulas for k disagree'
    q4 = R.add(R.add(R.mul(R.c(8), y4), R.mul(R.c(-48), y3)), R.add(R.add(R.mul(R.c(109), y2), R.mul(R.c(-105), y)), R.c(35)))
    assert R.iszero(q4)
    h = R.c(1, 2)
    qs = [R.mul(R.neg(h), k), R.add(h, R.mul(R.c(3, 2), k)), R.sub(R.c(-3, 2), k), R.one]    # t(t-1)(t-1/2)(t-k)
    ci = R.inv(c); q = []; pw = R.one
    for x in qs: pw = R.mul(pw, ci); q.append(R.mul(x, pw))                                     # q(t/c)
    b = shift(R, q, Y)                                                                          # (t - Y) q
    def ev(v):
        s = R.zero; pw = R.one
        for x in v: pw = R.mul(pw, Y); s = R.add(s, R.mul(x, pw))
        return s
    K = Kvec(R)
    assert R.isunit(c) and R.isunit(k) and R.isunit(R.sub(k, R.one))
    k2 = R.mul(k, k); cub = R.add(R.add(R.mul(R.c(18), R.mul(k2, k)), R.mul(R.c(-39), k2)), R.add(R.mul(R.c(25), k), R.c(-3)))
    assert R.isunit(cub), 'k on the cubic 18k^3-39k^2+25k-3'
    assert R.iszero(ev(K))
    a = J(R, q)
    for v in (J(R, a), J(R, T(R, a)), J(R, J(R, a)), J(R, b), J(R, T(R, b)), J(R, J(R, b))):     # int_0^Y of V + tV + JV
        assert R.iszero(ev(v)), 'a defining condition of P4 fails'
    N = null(R, [[ev([R.zero] * i + [R.one]) for i in range(7)]], 7)                           # elements of V_7 vanishing at Y
    ws = perp(R, N, 7, 6); assert len(ws) == 1; ws = ws[0]; assert R.isunit(ws[0])
    # w* is proportional to K/(t-(1-Y)) (the row of evaluation at Y, in the reflected variable)
    r = R.sub(R.one, Y); g = [R.zero] * 7; g[6] = K[6]
    for i in range(6, 0, -1): g[i - 1] = R.add(K[i - 1], R.mul(r, g[i]))
    assert R.iszero(g[0]); g = g[1:]
    assert all(R.iszero(R.sub(R.mul(g[0], ws[i]), R.mul(ws[0], g[i]))) for i in range(6)), 'w* is not K/(t-(1-Y))'
    return dict(c=c, k=k, q=q, b=b, ws=ws, K=K)


# ------------------------------------------------------------------ necessary conditions for right ends
def testA(R, Up):
    """right end of type A: U' = <J v0', (t-w') v0'>.  Returns True (may fit), False (fails at every point),
    or a string (cannot decide)."""
    Rr, pv = rref(R, [pad(R, u, 6) for u in Up]); assert len(pv) == 2
    if pv[0] != 0: return "U' in t^2P"
    e = Rr[1]; assert R.iszero(e[0])
    v = [R.mul(R.c(i + 1), x) for i, x in enumerate(e)][1:]                                     # v0' = e'
    return rank(R, [pad(R, x, 6) for x in (Up[0], Up[1], v, T(R, v))]) <= 3


def testP(R, U):
    """right end of family P4: K/(t-Y2) in U for a root Y2 of K/t.  Returns True if the gcd of K/t with the
    residuals is nonconstant (may fit), False if it is 1 (fails at every root Y2 and every point)."""
    K = Kvec(R)
    # g(Y2) = K/(t - Y2): coefficient lists in Y2 (polynomials over R) of the t^1..t^6 coefficients
    g = [None] * 7; g[6] = [K[6]]
    for i in range(6, 0, -1): g[i - 1] = padd(R, [K[i - 1]], pmul(R, [R.zero, R.one], g[i]))
    gt = g[1:]                                                                              # entries 1..6 (t^1..t^6)
    Rr, pv = rref(R, [pad(R, u, 6) for u in U]); assert len(pv) == 2
    res = []
    for j in range(6):
        r = gt[j]
        for i, pj in enumerate(pv): r = padd(R, r, pscale(R, R.neg(Rr[i][j]), gt[pj]))
        res.append(strip(R, r))
    G = [R.c(x) for x in KC]                                                                 # K/t as polynomial in Y2
    for r in res:
        if r: G = pgcd(R, G, r)
        if len(G) <= 1: return False
    return True


def testB(R, U, U7, detail=None):
    """right end of type B ([N3], Lemmas 1, 2).  Returns a list of verdicts, one per root y of the quadratic
    (True = may fit, False = fails at every point), or a string (cannot decide)."""
    K = Kvec(R); u1, u2 = [pad(R, u, 7) for u in U]
    B7, pv = rref(R, [pad(R, x, 7) for x in U7]); assert len(pv) == 5
    for x in (u1, u2, T(R, u1), T(R, u2), J(R, u1), J(R, u2), K):
        assert in_span(R, B7, pad(R, x, 7)), 'U + tU + JU + <K> not inside U_7(12)'
    co = lambda v: [pad(R, v, 7)[j] for j in pv]
    def rows(RR, yy, lift):
        """rows (t-y)u1, (t-y)u2, J u1, J u2, K in coordinates of U_7(12); y = None: u1, u2 (y = infinity)"""
        L = lambda v: [lift(x) for x in v]
        if yy is None: sh = [L(co(u)) for u in (u1, u2)]
        else: sh = [[RR.sub(x, RR.mul(yy, z)) for x, z in zip(L(co(T(R, u))), L(co(u)))] for u in (u1, u2)]
        return sh + [L(co(J(R, u1))), L(co(J(R, u2))), L(co(K))]
    d0 = det(R, rows(R, R.zero, lambda x: x)); d1 = det(R, rows(R, R.one, lambda x: x)); dm = det(R, rows(R, R.neg(R.one), lambda x: x))
    q2 = R.sub(R.mul(R.c(1, 2), R.add(d1, dm)), d0); q1 = R.mul(R.c(1, 2), R.sub(d1, dm))
    qd = strip(R, [d0, q1, q2])
    if not qd: return 'EXAMINE: q = 0 identically'
    # check the quadratic at a fourth point
    d2 = det(R, rows(R, R.c(2), lambda x: x)); assert R.iszero(R.sub(d2, peval(R, [d0, q1, q2], R.c(2))))
    def at_root(RR, yy, lift):
        M = rows(RR, yy, lift)
        N = null(RR, [[M[i][j] for i in range(5)] for j in range(5)], 5)
        if len(N) != 1: return 'EXAMINE: kernel of dimension %d' % len(N)
        a = N[0]; L = lambda v: [lift(x) for x in v]
        us = lin(RR, a[0], L(u1), a[1], L(u2)); up = lin(RR, a[2], L(u1), a[3], L(u2))
        if iszero(RR, us) or iszero(RR, up): return 'EXAMINE: u = 0'
        for v in (us, up):
            if not any(RR.isunit(x) for x in v):
                RR.inv(next(x for x in v if not RR.iszero(x))); raise AssertionError('not reached')
        Kl = L(K); p7 = lambda v: pad(RR, v, 7)
        if rank(RR, [us, up]) == 2:
            return ('independent', rank(RR, [p7(x) for x in (up, J(RR, us), Kl, J(RR, up), T(RR, up))]) <= 4)
        return ('parallel', all(rank(RR, [p7(x) for x in (J(RR, w), us, Kl, J(RR, us))]) <= 3 for w in (L(u1), L(u2))))
    found = []                                                                                # (ring degree, verdict)
    ident = lambda x: x
    if len(qd) == 3:
        R.inv(qd[2])                                                                          # a unit, or ZeroDivisor
        disc = R.sub(R.mul(q1, q1), R.mul(R.c(4), R.mul(q2, d0)))
        if R.iszero(disc): found.append((1, at_root(R, R.mul(R.neg(q1), R.inv(R.mul(R.c(2), q2))), ident)))
        else:
            R.inv(disc)                                                                       # a unit, or ZeroDivisor
            for R3, v in split_eval(R, pmonic(R, qd), 'y', lambda R3: at_root(R3, R3.gen, R3.lift)):
                found.append((R3.d, v))
    else:
        found.append((1, at_root(R, None, ident)))                                            # y = infinity
        if len(qd) == 2: found.append((1, at_root(R, R.mul(R.neg(qd[0]), R.inv(qd[1])), ident)))
    out = []
    for d, v in found:
        if isinstance(v, tuple):
            if detail is not None: detail.append('%s x%d' % (v[0], d))
            out.append(v[1])
        else: out.append(v)
    return out
