"""Tests of the dynamic-evaluation rules of exring.py (author: ../../one_more/order14_gamma_p4/) on small examples
with known zero divisors.  Checker A.  Usage: python3 test_exring.py AUTHORDIR

Every test compares the verdict computed by exring in a finite algebra R (a tower of quotients) with the verdict
computed separately at every point of R (every ring map R -> algebraic closure of Q).  The points are rational
in tests 1-4 and 6 (all moduli split over Q), so the per-point computation is exact (sympy over Q).  Test 5
uses points that are not rational and compares numerically (mpmath, 50 digits), which is enough for these
small integer matrices.
"""
import sys, random, itertools
sys.path.insert(0, sys.argv[1])
from fractions import Fraction
import sympy as sp
import mpmath as mpm
from exring import QQ, Simple, Ext, ZeroDivisor, split_eval, rref, rank, null, pgcd, strip, pmonic
import p4lib

rnd = random.Random(2026)
QF = QQ()
x = sp.Symbol('x'); s_ = sp.Symbol('s'); yv = sp.Symbol('y')
nfail = 0


def check(cond, msg):
    global nfail
    if not cond: nfail += 1; print('FAIL', msg)


def poly_from(m):
    """sympy poly coefficient list low->high of a monic product of (x - r)"""
    return [QF.c(int(c.p), int(c.q)) for c in reversed(sp.Poly(m, x).all_coeffs())]


def el_simple(R, coeffs):            # element of Ext(Q, m) from a coefficient list
    return R.reduce([QF.c(int(c)) for c in coeffs])


def ev_simple(a, r):                 # value of an fmpq_poly at a rational point r
    return sum(sp.Rational(int(a[i].p), int(a[i].q)) * r**i for i in range(a.degree() + 1)) if a != 0 else sp.Integer(0)


def roots_of(R):                     # rational roots of the modulus of a Simple ring
    P = sp.Poly(sum(sp.Rational(int(R.m[i].p), int(R.m[i].q)) * x**i for i in range(R.d + 1)), x)
    rs = sp.roots(P, filter='Q'); assert sum(rs.values()) == R.d, 'test modulus must split over Q'
    return list(rs)


# ---------------------------------------------------------------- test 1: rank/rref/null, one level
def test1(ntrials=60):
    pts = [1, 2, 3, -1]
    m = poly_from(sp.prod([x - r for r in pts]))
    nsplit = 0
    for trial in range(ntrials):
        nr, nc = rnd.randrange(2, 5), rnd.randrange(2, 6)
        # entries: random polynomials of degree <= 1 times random factors (x - r) to force rank drops at some points
        def entry():
            c = [rnd.randrange(-3, 4) for _ in range(2)]
            if rnd.random() < 0.5: c = [a for a in sp.Poly(sp.expand((c[0] + c[1] * x) * (x - rnd.choice(pts))), x).all_coeffs()[::-1]]
            return c
        E = [[entry() for _ in range(nc)] for _ in range(nr)]
        if rnd.random() < 0.5:                # make two rows equal at one point
            r0 = rnd.choice(pts); E[1] = [[int(a) for a in sp.Poly(sp.expand(sum(c * x**i for i, c in enumerate(E[0][j])) + (x - r0) * sum(c * x**i for i, c in enumerate(E[1][j]))), x).all_coeffs()[::-1]] for j in range(nc)]
        def fn(R):
            M = [[el_simple(R, e) for e in row] for row in E]
            Rr, pv = rref(R, M); N = null(R, M, nc)
            return Rr, pv, N
        res = split_eval(QF, m, 'x', fn)
        nsplit += len(res) > 1
        for R, (Rr, pv, N) in res:
            # R is Ext(QQ, m'): elements are tuples of rationals; points: roots of m'
            mp_ = sp.Poly(sum(sp.Rational(int(c.p), int(c.q)) * x**i for i, c in enumerate(R.m)), x)
            for r in sp.roots(mp_, filter='Q'):
                evt = lambda a: sum(sp.Rational(int(c.p), int(c.q)) * r**i for i, c in enumerate(a))
                Mp = sp.Matrix([[sum(c * r**i for i, c in enumerate(e)) for e in row] for row in E])
                Rref_p, pv_p = Mp.rref()
                check(list(pv_p) == pv, 'test1 pivots differ at x=%s' % r)
                check(sp.Matrix([[evt(a) for a in row] for row in Rr]) == Rref_p[:len(pv), :], 'test1 rref differs at x=%s' % r)
                Np = sp.Matrix([[evt(a) for a in v] for v in N]) if N else sp.zeros(0, nc)
                check(Np.rank() == len(N) == nc - Mp.rank() and (Mp * Np.T if N else sp.zeros(nr, 0)).is_zero_matrix, 'test1 null space wrong at x=%s' % r)
    print('test 1 (rank, rref, kernel in Q[x]/((x-1)(x-2)(x-3)(x+1)), %d random matrices): %d needed a split; failures so far %d' % (ntrials, nsplit, nfail))


# ---------------------------------------------------------------- test 2: two levels, splitting at the lower level
def test2():
    """B = Q[s]/((s-1)(s-2)), R = B[y]/(y^2 - s^2) = B[y]/((y-s)(y+s)): four rational points (1,+-1), (2,+-2).
    Matrices depending on s and y with rank drops at some of the four points."""
    Bm = poly_from((x - 1) * (x - 2))
    cases = [
        ('[[y - 1]]', lambda S, Y: [[Y - 1]]),
        ('[[y - s, 0], [0, s - 1]]', lambda S, Y: [[Y - S, 0], [0, S - 1]]),
        ('[[s*y + 1, y], [y, s]]', lambda S, Y: [[S * Y + 1, Y], [Y, S]]),
        ('[[y + 2, s - 2, y - s]]', lambda S, Y: [[Y + 2, S - 2, Y - S]]),
    ]
    for name, Mf in cases:
        def outer(B):
            S = B.gen; ys2 = B.neg(B.mul(S, S))
            def inner(R):
                Sl = R.lift(S); Yl = R.gen
                one = R.one
                def cv(e):
                    if isinstance(e, int): return R.c(e)
                    return e
                # build entries with ring operations
                class E:                      # tiny wrapper for arithmetic
                    def __init__(s, v): s.v = v
                    def __add__(s, o): return E(R.add(s.v, o.v if isinstance(o, E) else R.c(o)))
                    __radd__ = __add__
                    def __sub__(s, o): return E(R.sub(s.v, o.v if isinstance(o, E) else R.c(o)))
                    def __rsub__(s, o): return E(R.sub(R.c(o), s.v))
                    def __mul__(s, o): return E(R.mul(s.v, o.v if isinstance(o, E) else R.c(o)))
                    __rmul__ = __mul__
                M = [[(e.v if isinstance(e, E) else R.c(e)) for e in row] for row in Mf(E(Sl), E(Yl))]
                return rank(R, M)
            return split_eval(B, [ys2, B.zero, B.one], 'y', inner)
        res = split_eval(QF, Bm, 's', outer)
        # flatten and compare with the per-point ranks
        got = {}
        for B, lst in res:
            Bp = sp.Poly(sum(sp.Rational(int(c.p), int(c.q)) * x**i for i, c in enumerate(B.m)), x)
            for sv in sp.roots(Bp, filter='Q'):
                for R, rk in lst:
                    # R.m: coefficients in B (tuples); evaluate at s = sv
                    evB = lambda a: sum(sp.Rational(int(c.p), int(c.q)) * sv**i for i, c in enumerate(a))
                    mp_ = sp.Poly(sum(evB(c) * x**i for i, c in enumerate(R.m)), x)
                    for yr in sp.roots(mp_, filter='Q'):
                        got[(sv, yr)] = got.get((sv, yr), []) + [rk]
        want = {(sv, yr): sp.Matrix(Mf(sv, yr)).rank() for sv in (1, 2) for yr in (sv, -sv)}
        ok = sorted(got) == sorted(want) and all(got[k] == [want[k]] for k in want)
        check(ok, 'test2 %s: got %s want %s' % (name, got, want))
        print('test 2 %-28s components %s  ranks per point %s  %s' % (name, [(B.d, [R.d for R, _ in lst]) for B, lst in res], {str(k): v for k, v in got.items()}, 'ok' if ok else 'WRONG'))


# ---------------------------------------------------------------- test 3: a unit whose inversion meets a lower-level zero divisor
def test3():
    """B = Q[s]/(s(s-1)), R = B[y]/(y^2 - 2), a = s y + 1.  a is a unit of R (values 1 and 1 +- sqrt 2), but the
    Euclidean algorithm over B needs 1/s.  exring must not call a a non-unit and then conclude anything wrong:
    isunit says False (conservative); inv raises a ZeroDivisor of B; split_eval over B then gives two
    components on which a is a unit."""
    B = Simple(QF, [0, -1, 1], 's'); R = Ext(B, [B.c(-2), B.zero, B.one], 'y')
    a = R.add(R.mul(R.lift(B.gen), R.gen), R.one)
    print('test 3: isunit(s y + 1) in B[y]/(y^2-2), B = Q[s]/(s(s-1)):', R.isunit(a), '(conservative: it is a unit)')
    try: R.inv(a); check(False, 'test3: no ZeroDivisor')
    except ZeroDivisor as z: print('        inv raises ZeroDivisor at level', 'B' if z.ring is B else 'R' if z.ring is R else '?', 'factor', z.factor)
    res = split_eval(QF, [QF.c(0), QF.c(-1), QF.c(1)], 's', lambda B2: split_eval(B2, [B2.c(-2), B2.zero, B2.one], 'y',
                     lambda R2: rank(R2, [[R2.add(R2.mul(R2.lift(B2.gen), R2.gen), R2.one)]])))
    out = [(B2.d, [(R2.d, rk) for R2, rk in lst]) for B2, lst in res]
    print('        rank of [[s y + 1]] after splitting:', out)
    check(all(rk == 1 for _, lst in res for _, rk in lst) and sum(B2.d * R2.d for B2, lst in res for R2, _ in lst) == 4, 'test3 ranks')


# ---------------------------------------------------------------- test 4: polynomial gcd over a split algebra (the testP mechanism)
def test4():
    """R = Q[x]/((x-1)(x-2)(x-3)); gcd over R of f = (Z - x)(Z - 3) and g = (Z - 1)(Z - 5)(Z - 2x + 3).
    Per point: x=1: gcd Z-1 (and 2x-3 = -1); x=2: gcd 1? (f=(Z-2)(Z-3), g=(Z-1)(Z-5)(Z-1)) -> 1; x=3: f=(Z-3)^2,
    g=(Z-1)(Z-5)(Z-3) -> Z-3."""
    m = poly_from((x - 1) * (x - 2) * (x - 3))
    def fn(R):
        X = R.gen; c = R.c
        f = [R.mul(X, c(3)), R.neg(R.add(X, c(3))), R.one]                                       # Z^2 - (x+3) Z + 3x
        g1 = [c(5), c(-6), R.one]                                                               # (Z-1)(Z-5)
        h = [R.sub(c(3), R.mul(c(2), X)), R.one]                                                # Z - 2x + 3
        from exring import pmul
        g = pmul(R, g1, h)
        return len(pgcd(R, f, g)) - 1
    res = split_eval(QF, m, 'x', fn)
    got = {}
    for R, d in res:
        mp_ = sp.Poly(sum(sp.Rational(int(c.p), int(c.q)) * x**i for i, c in enumerate(R.m)), x)
        for r in sp.roots(mp_, filter='Q'): got[r] = d
    Z = sp.Symbol('Z')
    want = {r: sp.degree(sp.gcd((Z - r) * (Z - 3), (Z - 1) * (Z - 5) * (Z - 2 * r + 3)), Z) for r in (1, 2, 3)}
    print('test 4: gcd degrees per point', got, 'expected', want, 'components', [R.d for R, _ in res])
    check(got == want, 'test4')


# ---------------------------------------------------------------- test 5: irrational points, numerical comparison
def test5(ntrials=40):
    """B = Q[s]/(s^2 - 2), R = B[y]/((y - s)(y^2 - 3)) (6 irrational points), random matrices built from s, y
    whose rows carry factors that vanish at some points (y - s, y^2 - 3); ranks per component vs. ranks at the
    6 points (numerical)."""
    mpm.mp.dps = 50
    Bm = [QF.c(-2), QF.c(0), QF.c(1)]
    pts = []
    for sv in (mpm.sqrt(2), -mpm.sqrt(2)):
        for yr in (sv, mpm.sqrt(3), -mpm.sqrt(3)): pts.append((sv, yr))
    nsplit = 0
    for trial in range(ntrials):
        nr, nc = rnd.randrange(2, 4), rnd.randrange(2, 5)
        base = [[(rnd.randrange(-2, 3), rnd.randrange(-2, 3), rnd.randrange(-2, 3)) for _ in range(nc)] for _ in range(nr)]
        fac = [rnd.choice([None, 'y-s', 'y2-3', 'sy-1']) for _ in range(nr)]
        def val(S, Y, e, f, ring=None):
            a, b_, c = e
            if ring is None:
                v = a + b_ * S + c * Y
                if f == 'y-s': v *= (Y - S)
                if f == 'y2-3': v *= (Y * Y - 3)
                if f == 'sy-1': v *= (S * Y - 1)
                return v
            R = ring
            v = R.add(R.add(R.c(a), R.mul(R.c(b_), S)), R.mul(R.c(c), Y))
            if f == 'y-s': v = R.mul(v, R.sub(Y, S))
            if f == 'y2-3': v = R.mul(v, R.sub(R.mul(Y, Y), R.c(3)))
            if f == 'sy-1': v = R.mul(v, R.sub(R.mul(S, Y), R.one))
            return v
        res = split_eval(QF, Bm, 's', lambda B: split_eval(B, [B.mul(B.c(3), B.gen), B.c(-3), B.neg(B.gen), B.one], 'y',
                         lambda R: rank(R, [[val(R.lift(B.gen), R.gen, base[i][j], fac[i], R) for j in range(nc)] for i in range(nr)])))
        comps = [(B, R, rk) for B, lst in res for R, rk in lst]
        nsplit += len(comps) > 1
        check(sum(B.d * R.d for B, R, _ in comps) == 6, 'test5 degrees')
        for sv, yr in pts:
            Mn = mpm.matrix([[val(sv, yr, base[i][j], fac[i]) for j in range(nc)] for i in range(nr)])
            sv_ = mpm.svd(Mn, compute_uv=False); rk = sum(1 for z in sv_ if abs(z) > mpm.mpf(10)**-30)
            # find the component containing this point
            hit = []
            for B, R, rkc in comps:
                bval = sum(mpm.mpf(int(c.p)) / int(c.q) * sv**i for i, c in enumerate(B.m))
                if abs(bval) > 1e-30: continue
                evB = lambda a: sum(mpm.mpf(int(c.p)) / int(c.q) * sv**i for i, c in enumerate(a))
                rv = sum(evB(c) * yr**i for i, c in enumerate(R.m))
                if abs(rv) < 1e-30: hit.append(rkc)
            check(hit == [rk], 'test5 point (%s, %s): components %s, numerical rank %d' % (mpm.nstr(sv, 5), mpm.nstr(yr, 5), hit, rk))
    print('test 5 (tower Q[s]/(s^2-2)[y]/((y-s)(y^2-3)), %d random matrices): %d needed a split; failures so far %d' % (ntrials, nsplit, nfail))


# ---------------------------------------------------------------- test 6: p4lib tests in a split algebra
def test6():
    """testA in R = Q[x]/((x-1)(x-2)): U' = <J v + (x-1) r, (t-3) v> is a planted type-A plane at x = 1 and
    a generic plane at x = 2.  testA must split and return True on the component x=1 and False on x=2."""
    m = poly_from((x - 1) * (x - 2))
    v = [3, -1, 2, 0, 1]; r = [1, 0, -2, 1, 0, 1]
    def fn(R):
        c = R.c; X = R.gen
        vv = [c(a) for a in v]; rr = [c(a) for a in r]
        a = p4lib.pad(R, p4lib.J(R, vv), 6); xm1 = R.sub(X, R.one)
        a = [R.add(ai, R.mul(xm1, ri)) for ai, ri in zip(a, rr)]
        b = p4lib.pad(R, p4lib.shift(R, vv, c(3)), 6)
        return p4lib.testA(R, [a, b])
    res = split_eval(QF, m, 'x', fn)
    got = {}
    for R, vrd in res:
        mp_ = sp.Poly(sum(sp.Rational(int(cc.p), int(cc.q)) * x**i for i, cc in enumerate(R.m)), x)
        for rt in sp.roots(mp_, filter='Q'): got[rt] = vrd
    print('test 6: testA per point', got, '(expected {1: True, 2: False})')
    check(got == {1: True, 2: False}, 'test6')


# ---------------------------------------------------------------- test 7: a modulus that is not squarefree (precondition)
def test7():
    """Q[x]/(x^2): the element x is a nonzero nilpotent.  The split rule would cut x^2 into x * x, two factors
    that are not coprime, so the point x = 0 would be counted twice.  This shows that squarefree moduli are a
    necessary precondition of split_eval; p4run.py makes every modulus squarefree before use."""
    res = split_eval(QF, [QF.c(0), QF.c(0), QF.c(1)], 'x', lambda R: rank(R, [[R.gen]]))
    print('test 7: Q[x]/(x^2), rank of [[x]] by components (degree, rank):', [(R.d, rk) for R, rk in res], '(one point counted twice: precondition)')


test1(); test2(); test3(); test4(); test5(); test6(); test7()
print('failures:', nfail)
print('done')
