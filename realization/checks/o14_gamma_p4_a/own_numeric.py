"""Checker A: independent numerical evaluation of family P4 against the three right-end tests, written from the
text of [N5] Section 6 and [N3] Lemmas 1, 2 (not from the author's code).  mpmath, 100 digits.  [N] only.

For each of the 24 pairs (y, Y) (y a root of the quartic, Y a root of K/t), all candidate planes of the cases
A', B1, B2 are found numerically (as roots of one maximal minor, then filtered by the smallest singular value),
and at each the quantities that decide testA, testB and testP are computed with singular values.  Printed:
the number of candidate points per case and the smallest relative singular value that has to be nonzero for
each decision (a "margin"); the largest one that has to be zero (the "noise").  Threshold 1e-50.  Usage: python3 own_numeric.py
"""
import mpmath as mp
from math import factorial
mp.mp.dps = 100
EPS = mp.mpf(10) ** -50            # threshold between "zero" and "nonzero" relative singular values
KF = [0, 1, -27, 225, -825, 1485, -1287, 429]      # K, coefficients of t^0..t^7
GR = [[mp.mpf(factorial(i) * factorial(j)) / factorial(i + j + 1) for j in range(9)] for i in range(9)]
stats = {}


def note(key, val, kind):
    """kind 'nz': val must be > EPS (record the minimum); 'z': val must be < EPS (record the maximum)"""
    lo, hi, n = stats.get((key, kind), (mp.inf, mp.mpf(0), 0))
    stats[(key, kind)] = (min(lo, val), max(hi, val), n + 1)
    if kind == 'nz' and val < EPS: raise AssertionError('expected nonzero: %s %s' % (key, mp.nstr(val, 5)))
    if kind == 'z' and val > EPS: raise AssertionError('expected zero: %s %s' % (key, mp.nstr(val, 5)))


# ---------------- polynomials: lists of coefficients of t^0, t^1, ...
def P(v, n): v = list(v); assert all(abs(a) < mp.mpf(10)**-45 for a in v[n + 1:]), 'degree'; return (v + [mp.mpc(0)] * (n + 1))[:n + 1]
def J(v): return [mp.mpc(0)] + [a / (i + 1) for i, a in enumerate(v)]
def T(v): return [mp.mpc(0)] + list(v)
def add(*terms):
    n = max(len(v) for c, v in terms); out = [mp.mpc(0)] * n
    for c, v in terms:
        for i, a in enumerate(v): out[i] += c * a
    return out
def sh(v, w): return add((1, T(v)), (-w, v + [0]))            # (t - w) v
def ev(v, x): return sum(a * x**i for i, a in enumerate(v))
def B(f, g): return sum(f[i] * g[j] * GR[i][j] for i in range(len(f)) for j in range(len(g)) if f[i] != 0 and g[j] != 0)


def svals(rows):
    A = mp.matrix([[mp.mpc(a) for a in r] for r in rows])
    S = mp.svd_c(A, compute_uv=False)
    return sorted([abs(s) for s in S], reverse=True)


def nullspace(rows, n, dim):
    """basis of the null space (dimension dim, checked by singular values) of the matrix rows (k x n)"""
    A = mp.matrix([[mp.mpc(a) for a in r] for r in rows] + [[0] * n] * max(0, n - len(rows)))
    U, S, V = mp.svd_c(A, full_matrices=True)
    s = sorted([abs(x) for x in S], reverse=True)
    note('nullspace dim %d: gap' % dim, s[n - dim - 1] / s[0], 'nz')
    if dim: note('nullspace dim %d: zero' % dim, s[n - dim] / s[0], 'z')
    idx = sorted(range(n), key=lambda i: -abs(S[i]))
    return [[mp.conj(V[i, j]) for j in range(n)] for i in idx[n - dim:]]


def perp(F, n, dim):
    """g in V_n (zero constant term) with B(f, g) = 0 for all f in F; returned as coefficient lists length n+1"""
    rows = [[sum(f[i] * GR[i][j] for i in range(len(f))) for j in range(1, n + 1)] for f in F]
    return [[mp.mpc(0)] + v for v in nullspace(rows, n, dim)]


def rel_rank_gap(rows, r):
    """relative singular value number r+1 (0 if fewer rows): decides rank <= r"""
    s = svals(rows); return s[r] / s[0] if len(s) > r else mp.mpf(0)


def roots(c_low_to_high):
    c = list(c_low_to_high)
    while abs(c[-1]) < mp.mpf(10)**-40 * max(abs(a) for a in c): c.pop()
    return mp.polyroots(c[::-1], maxsteps=400, extraprec=400) if len(c) > 1 else []


def lsq(A, rhs):
    """least squares (normal equations, enough at this precision): returns x and the residual norm"""
    m, n = len(A), len(A[0])
    N = mp.matrix([[sum(mp.conj(A[k][i]) * A[k][j] for k in range(m)) for j in range(n)] for i in range(n)])
    r = mp.matrix([sum(mp.conj(A[k][i]) * rhs[k] for k in range(m)) for i in range(n)])
    x = mp.lu_solve(N, r); x = [x[i] for i in range(n)]
    res = mp.sqrt(sum(abs(sum(A[k][j] * x[j] for j in range(n)) - rhs[k])**2 for k in range(m)))
    return x, res


def polyfit(xs, vals, d):
    """coefficients (low to high) of the polynomial of degree <= d through (xs, vals) (first d+1 points); check the rest"""
    A = mp.matrix([[x**j for j in range(d + 1)] for x in xs[:d + 1]])
    c = mp.lu_solve(A, mp.matrix(vals[:d + 1])); c = [c[i] for i in range(d + 1)]
    for x, v in zip(xs[d + 1:], vals[d + 1:]):
        note('interpolation check', abs(ev(c, x) - v) / (1 + abs(v)), 'z')
    return c


# ---------------- the P4 half at (y, Y)
def half(y, Y):
    s = None
    # k from the defining conditions (linear in k): int_0^y g = 0 for g in V + sV + JV, V = <Jq, (s-y)q>
    def conds(k):
        q = add((1, [0, 0, 0, 0, 1]), (-(mp.mpf(3) / 2 + k), [0, 0, 0, 1]), ((mp.mpf(1) / 2 + mp.mpf(3) / 2 * k), [0, 0, 1]), (-k / 2, [0, 1]))
        a = J(q); b = sh(q, y)
        return [ev(J(g), y) for g in (a, T(a), J(a), b, T(b), J(b))], q
    c0, _ = conds(mp.mpf(0)); c1, _ = conds(mp.mpf(1))
    i = max(range(6), key=lambda i: abs(c1[i] - c0[i])); k = -c0[i] / (c1[i] - c0[i])
    cv, q = conds(k)
    note('P4 conditions int_0^y', max(abs(x) for x in cv), 'z')
    note('k not 0, 1, cubic', min(abs(k), abs(k - 1), abs(18 * k**3 - 39 * k**2 + 25 * k - 3)), 'nz')
    c = Y / y
    qt = [a / c**i for i, a in enumerate(q)]           # q(t/c)
    b = sh(qt, Y)                                      # (t - Y) q(t/c), degree 5
    note('K(Y)', abs(ev(KF, Y)), 'z')
    # K spans the annihilator of V_6 in V_7
    note('K orthogonal to V_6', max(abs(B(KF, [0] * j + [1])) for j in range(1, 7)), 'z')
    # w*: B(t^i, w*) = Y^i, i = 1..7 (least squares; consistent since K(Y) = 0)
    A = [[GR[i][j] for j in range(1, 7)] for i in range(1, 8)]
    sol, _ = lsq(A, [Y**i for i in range(1, 8)]); ws = [mp.mpc(0)] + sol
    note('w* residual', max(abs(B([0] * i + [1], ws) - Y**i) for i in range(1, 8)), 'z')
    # w* is proportional to K/(t - (1 - Y))
    r = 1 - Y
    # synthetic division of K by (t - r): K = (t - r) h
    h = [mp.mpc(0)] * 7; h[6] = mp.mpc(KF[7])
    for i in range(6, 0, -1): h[i - 1] = KF[i] + r * h[i]
    note('K(1-Y) = 0', abs(ev(KF, r)), 'z')
    note('w* parallel to K/(t-(1-Y))', rel_rank_gap([ws[1:], h[1:]], 1), 'z')
    # w* orthogonal to Q_2(b) (all of these vanish at Y)
    Q2 = [b, T(b), T(T(b)), J(b), T(J(b)), J(J(b))]
    note('w* orthogonal to Q_2(b)', max(abs(B(x, ws)) for x in Q2), 'z')
    return dict(b=b, ws=ws, Q2=Q2)


# ---------------- tests, from the text
def testA(Up):
    u1, u2 = [P(u, 6) for u in Up]
    # generator of U' cap t^2 P
    if abs(u1[1]) < abs(u2[1]): u1, u2 = u2, u1
    note('testA: U\' not inside t^2P', max(abs(u1[1]), abs(u2[1])) / max(abs(a) for a in u1), 'nz')
    e = add((u1[1], u2), (-u2[1], u1))
    assert abs(e[1]) < mp.mpf(10)**-80
    v = [(m + 1) * e[m + 1] for m in range(6)]             # v0' = e' (coefficients of t^0..t^5); e' has no constant term
    assert abs(v[0]) < mp.mpf(10)**-80; v[0] = mp.mpc(0)
    return rel_rank_gap([P(x, 7)[1:] for x in (u1, u2, v, T(v))], 3)     # testA "fits" iff this is 0


def testB(U, U7):
    """[N3] Lemmas 1, 2.  Returns list of (branch, margin) over the roots y; margin > 0 means 'fails'."""
    K = [mp.mpc(a) for a in KF]
    u1, u2 = [P(u, 7) for u in U]
    Bm = [P(x, 7)[1:] for x in U7]
    # coordinates in U7 by least squares; membership checked by the residual
    Mt = [[Bm[i][j] for i in range(5)] for j in range(7)]
    def co(v):
        v = P(v, 7)[1:]; x, r = lsq(Mt, v)
        note('testB: vector in U_7(12)', r / (1 + mp.norm(mp.matrix(v))), 'z'); return x
    for x in (u1, u2, T(u1), T(u2), J(u1), J(u2), K): co(x)
    def rows(yy):
        if yy is None: sh_ = [co(u1), co(u2)]
        else: sh_ = [co(sh(u1, yy)), co(sh(u2, yy))]
        return sh_ + [co(J(u1)), co(J(u2)), co(K)]
    d = [mp.det(mp.matrix(rows(mp.mpf(z)))) for z in (0, 1, -1, 2)]
    qc = polyfit([0, 1, -1, 2], d, 2)
    scale = max(abs(a) for a in qc)
    note('testB: quadratic not identically 0', scale, 'nz')
    ys = list(roots(qc))
    if abs(qc[2]) < mp.mpf(10)**-40 * scale: ys = [None] + ys
    note('testB: number of roots (incl. infinity) is 2', mp.mpf(0) if len(ys) == 2 else mp.mpf(1), 'z')
    out = []
    for yy in ys:
        Mr = rows(yy)
        s = svals(Mr); note('testB: q(y) = 0', s[4] / s[0], 'z'); note('testB: kernel is a line', s[3] / s[0], 'nz')
        a = nullspace([[Mr[i][j] for i in range(5)] for j in range(5)], 5, 1)[0]
        us = add((a[0], u1), (a[1], u2)); up = add((a[2], u1), (a[3], u2))
        nus = mp.norm(mp.matrix(us)); nup = mp.norm(mp.matrix(up))
        note('testB: u_s, u_p nonzero', min(nus, nup), 'nz')
        ind = rel_rank_gap([us, up], 1)
        if ind > EPS:
            note('testB: u_s, u_p independent', ind, 'nz')
            m = rel_rank_gap([P(x, 7)[1:] for x in (up, J(us), K, J(up), T(up))], 4)
            out.append(('independent', m))
        else:
            m = max(rel_rank_gap([P(x, 7)[1:] for x in (J(w), us, K, J(us))], 3) for w in (u1, u2))
            out.append(('parallel', m))
    return out


def Kdiv(Y2):
    h = [mp.mpc(0)] * 7; h[6] = mp.mpc(KF[7])
    for i in range(6, 0, -1): h[i - 1] = KF[i] + Y2 * h[i]
    assert abs(h[0]) < mp.mpf(10)**-40
    return h


KROOTS = roots(KF[1:])


def testP(U):
    return min(rel_rank_gap([P(u, 6)[1:] for u in U] + [Kdiv(Y2)[1:]], 2) for Y2 in KROOTS)


def run_tests(U, U7, Up, tag, res):
    # consistency: U' = U7^perp, U7 = U'^perp
    note('U\' = U_7^perp', max(abs(B(P(x, 7), P(u, 6))) for x in U7 for u in Up), 'z')
    note('U orthogonal to U\'+tU\'+JU\'', max(abs(B(P(w, 7), P(u, 6))) for u in U for up in Up for w in (up, T(up), J(up))), 'z')
    note('control: testP(U\') fits', testP(Up), 'z')
    a = testA(Up); b = testB(U, U7); p = testP(U)
    note('testA fails (margin)', a, 'nz'); note('testP fails (margin)', p, 'nz')
    for br, m in b: note('testB fails, branch %s (margin)' % br, m, 'nz')
    key = (tag, tuple(br for br, _ in b)); res[key] = res.get(key, 0) + 1


def finish(ws, u2, tag, res):
    W = [P(x, 7) for v in (ws, u2) for x in (v, T(v), J(v))]
    s = svals([w[1:] for w in W])
    note(tag + ': rank of U\'+tU\'+JU\' is 5 (sigma_5)', s[4] / s[0], 'nz')
    note(tag + ': rank of U\'+tU\'+JU\' is 5 (sigma_6)', s[5] / s[0], 'z')
    U = perp(W, 6, 2); U7 = perp([ws, u2], 7, 5); Up = perp(U7, 6, 2)
    note(tag + ': U\' = <w*, u2>', rel_rank_gap([P(x, 6)[1:] for x in Up + [ws, u2]], 2), 'z')
    run_tests(U, U7, Up, tag, res)


def one_pair(y, Y, res):
    D = half(y, Y); b, ws, Q2 = D['b'], D['ws'], D['Q2']
    Jb = J(b); JJb = J(Jb)
    # ---- A': K = (e0 + e1 t + e2 t^2) b + (e3 + e4 t) Jb + e5 J^2 b
    Mt = [[P(x, 7)[j] for x in Q2] for j in range(1, 8)]
    e, resid = lsq(Mt, [mp.mpc(a) for a in KF[1:]])
    note("A': K in Q_2(b)", resid, 'z'); note("A': rank Q_2(b) = 6", rel_rank_gap([P(x, 7)[1:] for x in Q2], 5), 'nz')
    ws_ = roots([e[0], e[1], e[2]]); note("A': two finite roots w", mp.mpf(0) if len(ws_) == 2 else mp.mpf(1), 'z')
    for w in ws_:
        be = sh(b, w)
        U = [P(Jb, 6), P(be, 6)]
        U7r = [P(x, 7) for x in (Jb, T(Jb), JJb, be, T(be))]
        note("A': U_7 rank 5", rel_rank_gap([x[1:] for x in U7r], 4), 'nz')
        note("A': K in U_7", rel_rank_gap([x[1:] for x in U7r] + [KF[1:]], 5), 'z')
        note("A': J(t-w)b in U_7", rel_rank_gap([x[1:] for x in U7r] + [P(J(be), 7)[1:]], 5), 'z')
        Up = perp(U7r, 6, 2)
        run_tests(U, U7r, Up, "A'", res)
    # ---- B1: u2 orthogonal to Jb, tJb, J^2 b; U' = <w*, u2>
    S = perp([Jb, T(Jb), JJb], 6, 3)
    note('B1: w* in S', rel_rank_gap([x[1:] for x in S] + [ws[1:]], 3), 'z')
    # complement of w* in S: project out w*
    nw = sum(abs(a)**2 for a in ws)
    Sc = [add((1, x), (-sum(mp.conj(ws[i]) * x[i] for i in range(7)) / nw, ws)) for x in S]
    # two independent ones (Gram-Schmidt, keep the vectors that are not ~0)
    basis = []
    for v in sorted(Sc, key=lambda v: -mp.norm(mp.matrix(v))):
        for bv in basis: v = add((1, v), (-sum(mp.conj(bv[i]) * v[i] for i in range(7)) / sum(abs(a)**2 for a in bv), bv))
        if mp.norm(mp.matrix(v)) > mp.mpf(10)**-40: basis.append(v)
    assert len(basis) == 2, len(basis)
    s1, s2 = basis
    note('B1: S/w* has dimension 2', rel_rank_gap([ws[1:], s1[1:], s2[1:]], 2), 'nz')
    def Wmu(mu):
        u2 = add((1, s1), (mu, s2)) if mu is not None else s2
        return [P(x, 7)[1:] for v in (ws, u2) for x in (v, T(v), J(v))], u2
    def minors(rows): return [mp.det(mp.matrix([[r[j] for j in range(7) if j != s_] for r in rows])) for s_ in range(7)]
    xs = [mp.mpf(i) / 3 for i in range(-3, 4)]
    Ms = [minors(Wmu(x)[0]) for x in xs]
    polys = [polyfit(xs, [m[s_] for m in Ms], 3) for s_ in range(7)]
    best = max(polys, key=lambda c: abs(c[3]))
    cands = list(roots(best)) + [None]
    nb1 = 0
    for mu in cands:
        rows, u2 = Wmu(mu)
        s = svals(rows)
        if s[5] / s[0] > EPS: note('B1: non-candidate rejected (sigma_6)', s[5] / s[0], 'nz'); continue
        nb1 += 1; finish(ws, u2, 'B1' + (' mu=inf' if mu is None else ''), res)
    res[('B1 count',)] = res.get(('B1 count',), 0) + nb1
    # ---- B2: c_12 = c_11 = nu; u2 = (0, u_2..u_6) orthogonal to (t-nu)b, t(t-nu)b, J(t-nu)b, J^2 b
    def cond(nu):
        be = sh(b, nu) if nu is not None else b
        return [[sum(P(x, 7)[i] * GR[i][j] for i in range(8)) for j in range(2, 7)] for x in (be, T(be), J(be), JJb)]
    def cof(M): return [(-1)**s_ * mp.det(mp.matrix([[r[j] for j in range(5) if j != s_] for r in M])) for s_ in range(5)]
    xs = [mp.mpf(i) / 4 for i in range(-6, 7)]
    Cv = [cof(cond(x)) for x in xs]
    C = [polyfit(xs, [c[s_] for c in Cv], 3) for s_ in range(5)]
    # content: no nu where all cofactors vanish
    best = max(C, key=lambda c: abs(c[3]))
    for nu in roots(best):
        note('B2: cofactor vector nonzero at roots of one cofactor (content 1)', max(abs(ev(c, nu)) for c in C) / max(abs(a) for c in C for a in c), 'nz')
    def u2n(nu): return [mp.mpc(0), mp.mpc(0)] + [ev(c, nu) for c in C]
    Ms = [minors([P(x, 7)[1:] for v in (ws, u2n(x_)) for x in (v, T(v), J(v))]) for x_ in xs]
    polys = [polyfit(xs, [m[s_] for m in Ms], 9) for s_ in range(7)]
    best = max(polys, key=lambda c: abs(c[9]))
    rts = list(roots(best))
    # cluster (double roots)
    cl = []
    for r in rts:
        for c_ in cl:
            if abs(c_[0] - r) < mp.mpf(10)**-20: c_.append(r); break
        else: cl.append([r])
    nb2 = 0; mult = []
    for c_ in cl:
        nu = sum(c_) / len(c_)
        u2 = u2n(nu)
        rows = [P(x, 7)[1:] for v in (ws, u2) for x in (v, T(v), J(v))]
        s = svals(rows)
        if s[5] / s[0] > EPS: note('B2: non-candidate rejected (sigma_6)', s[5] / s[0], 'nz'); continue
        # refine: the conditions are exact for u2n(nu) at any nu; only the rank condition depends on nu
        nb2 += 1; mult.append(len(c_)); finish(ws, u2, 'B2', res)
    res[('B2 count',)] = res.get(('B2 count',), 0) + nb2
    res[('B2 multiplicities', tuple(sorted(mult)))] = res.get(('B2 multiplicities', tuple(sorted(mult))), 0) + 1
    # nu = infinity
    Ni = nullspace(cond(None), 5, 1)
    u2 = [mp.mpc(0), mp.mpc(0)] + Ni[0]
    s = svals([P(x, 7)[1:] for v in (ws, u2) for x in (v, T(v), J(v))])
    note('B2: nu = infinity is not a candidate (sigma_6)', s[5] / s[0], 'nz')


if __name__ == '__main__':
    import time
    t0 = time.time()
    ys = mp.polyroots([8, -48, 109, -105, 35], maxsteps=200, extraprec=200)
    res = {}
    for y in ys:
        for Y in KROOTS:
            one_pair(mp.mpc(y), mp.mpc(Y), res)
    print('points per case and branches of testB (over the 24 pairs):')
    for k_, v in sorted(res.items(), key=str): print('  %4d' % v, k_)
    print('decisions (relative singular values; nz = must be nonzero: minimum shown; z = must be zero: maximum shown):')
    for (key, kind), (lo, hi, n) in sorted(stats.items()):
        print('  %-3s %-70s n=%5d  %s' % (kind, key, n, mp.nstr(lo if kind == 'nz' else hi, 3)))
    print('all decisions consistent with threshold 1e-50; time %.0f s' % (time.time() - t0))
