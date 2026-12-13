"""Exact arithmetic in towers of finite algebras over Q (or over F_p), with 'dynamic evaluation'.

A ring here is Q, F_p, or B[x]/(m(x)) with B a ring of this kind and m monic over B.  If m is squarefree and
B is a product of fields, so is B[x]/(m); the ring is then a product of fields whose factors correspond to
the roots of m over the algebraic closure.  We never factor m.  Instead every inversion is checked: an
element is inverted only if it is a unit, i.e. nonzero in every factor (gcd with m is 1).  If a nonzero
element that is not a unit is met where a decision depends on it, ZeroDivisor is raised (fail fast).
Consequently every decision taken by the algorithms below (a pivot exists, a vector is zero, a minor is a
unit) holds simultaneously at every root of every modulus, i.e. at every point of the corresponding finite
set over the algebraic closure.  'Zero' is tested exactly (the reduced representative is the zero polynomial).
"""
from flint import fmpq_poly, fmpq, nmod_poly, nmod
from fractions import Fraction


class ZeroDivisor(Exception):
    """raised when a nonzero non-unit is met; ring and factor (a nontrivial monic factor of its modulus,
    as a coefficient list over ring.base) are given when known, so that the caller can split the ring"""
    def __init__(s, msg, ring=None, factor=None): Exception.__init__(s, msg); s.ring = ring; s.factor = factor


class QQ:
    """the rationals"""
    name = 'Q'
    char = 0
    def __init__(s): s.zero = fmpq(0); s.one = fmpq(1)
    def c(s, a, b=1): return fmpq(a, b)
    def add(s, a, b): return a + b
    def sub(s, a, b): return a - b
    def mul(s, a, b): return a * b
    def neg(s, a): return -a
    def iszero(s, a): return a == 0
    def inv(s, a):
        if a == 0: raise ZeroDivisor('inverse of 0 in Q')
        return 1 / a
    def isunit(s, a): return a != 0
    def degree(s): return 1


class GF:
    """the prime field F_p"""
    def __init__(s, p): s.p = p; s.char = p; s.name = 'F_%d' % p; s.zero = nmod(0, p); s.one = nmod(1, p)
    def c(s, a, b=1):
        b = nmod(b, s.p)
        if b == 0: raise ZeroDivisor('denominator divisible by p')
        return nmod(a, s.p) / b
    def add(s, a, b): return a + b
    def sub(s, a, b): return a - b
    def mul(s, a, b): return a * b
    def neg(s, a): return -a
    def iszero(s, a): return a == 0
    def inv(s, a):
        if a == 0: raise ZeroDivisor('inverse of 0 in F_p')
        return 1 / a
    def isunit(s, a): return a != 0
    def degree(s): return 1


class Simple:
    """K[x]/(m) for K = Q (fmpq_poly) or F_p (nmod_poly); m monic, given by its coefficient list (low to high)"""
    def __init__(s, base, m, name='x'):
        s.base = base; s.char = base.char
        if base.char == 0: s.P = lambda cs: fmpq_poly([x if isinstance(x, fmpq) else fmpq(x) for x in cs])
        else: s.P = lambda cs: nmod_poly([int(x) for x in cs], base.p)
        m = [base.c(x.numerator, x.denominator) if isinstance(x, Fraction) else base.c(x) for x in m]
        s.m = s.P(m); assert s.m.leading_coefficient() == 1 and s.m.degree() >= 1, 'modulus must be monic'
        s.d = s.m.degree(); s.name = '%s[%s]/(deg %d)' % (base.name, name, s.d)
        s.zero = s.P([0]); s.one = s.P([1]); s.gen = s.P([0, 1]) % s.m
    def c(s, a, b=1): return s.P([s.base.c(a, b)])
    def lift(s, a): return s.P([a])
    def add(s, a, b): return a + b
    def sub(s, a, b): return a - b
    def mul(s, a, b): return (a * b) % s.m
    def neg(s, a): return -a
    def iszero(s, a): return a == 0
    def inv(s, a):
        if a == 0: raise ZeroDivisor('inverse of 0 in ' + s.name)
        g, u, v = a.xgcd(s.m)
        if g.degree() > 0: raise ZeroDivisor('zero divisor in %s: gcd of degree %d' % (s.name, g.degree()), s, [g[i] for i in range(g.degree() + 1)])
        return (u * s.P([s.base.inv(g[0])])) % s.m
    def isunit(s, a):
        if a == 0: return False
        return a.gcd(s.m).degree() == 0
    def degree(s): return s.d * s.base.degree()


class Ext:
    """B[x]/(m), m monic of degree d over B; elements are tuples of d elements of B"""
    def __init__(s, base, m, name='x'):
        s.base = base; s.char = base.char; B = base
        m = [B.c(x.numerator, x.denominator) if isinstance(x, Fraction) else B.c(x) if isinstance(x, int) else x for x in m]
        assert B.iszero(B.sub(m[-1], B.one)), "modulus must be monic"
        s.m = m; s.d = len(m) - 1; assert s.d >= 1
        s.zero = tuple([B.zero] * s.d); s.one = tuple([B.one] + [B.zero] * (s.d - 1))
        s.gen = s.reduce([B.zero, B.one]); s.name = '%s[%s]/(deg %d)' % (B.name, name, s.d)
    def c(s, a, b=1): return tuple([s.base.c(a, b)] + [s.base.zero] * (s.d - 1))
    def lift(s, a): return tuple([a] + [s.base.zero] * (s.d - 1))
    def reduce(s, r):
        B = s.base; r = list(r); d = s.d
        for k in range(len(r) - 1, d - 1, -1):
            c = r[k]
            if B.iszero(c): continue
            for i in range(d): r[k - d + i] = B.sub(r[k - d + i], B.mul(c, s.m[i]))
            r[k] = B.zero
        r = r[:d] + [B.zero] * (d - len(r)); return tuple(r)
    def add(s, a, b): return tuple(s.base.add(x, y) for x, y in zip(a, b))
    def sub(s, a, b): return tuple(s.base.sub(x, y) for x, y in zip(a, b))
    def neg(s, a): return tuple(s.base.neg(x) for x in a)
    def mul(s, a, b):
        B = s.base; r = [B.zero] * (2 * s.d - 1)
        for i, x in enumerate(a):
            if B.iszero(x): continue
            for j, y in enumerate(b):
                if B.iszero(y): continue
                r[i + j] = B.add(r[i + j], B.mul(x, y))
        return s.reduce(r)
    def iszero(s, a): return all(s.base.iszero(x) for x in a)
    def inv(s, a):
        if s.iszero(a): raise ZeroDivisor('inverse of 0 in ' + s.name)
        B = s.base
        g, u, _ = pxgcd(B, strip(B, list(a)), list(s.m))      # g = u a + v m, g monic
        if len(g) > 1: raise ZeroDivisor('zero divisor in %s: gcd of degree %d' % (s.name, len(g) - 1), s, g)
        return s.reduce(u)
    def isunit(s, a):
        try: s.inv(a); return True
        except ZeroDivisor: return False
    def degree(s): return s.d * s.base.degree()


# ---------- univariate polynomials over a ring R: lists of coefficients, low to high ----------
def strip(R, f):
    f = list(f)
    while f and R.iszero(f[-1]): f.pop()
    return f
def padd(R, f, g):
    n = max(len(f), len(g)); Z = R.zero
    return strip(R, [R.add(f[i] if i < len(f) else Z, g[i] if i < len(g) else Z) for i in range(n)])
def psub(R, f, g): return padd(R, f, [R.neg(x) for x in g])
def pmul(R, f, g):
    if not f or not g: return []
    r = [R.zero] * (len(f) + len(g) - 1)
    for i, x in enumerate(f):
        for j, y in enumerate(g): r[i + j] = R.add(r[i + j], R.mul(x, y))
    return strip(R, r)
def pscale(R, c, f): return strip(R, [R.mul(c, x) for x in f])
def pdivmod(R, f, g):
    """division by g whose leading coefficient must be a unit (else ZeroDivisor)"""
    g = strip(R, g); assert g, 'division by the zero polynomial'
    li = R.inv(g[-1]); f = strip(R, f); q = [R.zero] * max(len(f) - len(g) + 1, 0)
    while len(f) >= len(g):
        c = R.mul(f[-1], li); k = len(f) - len(g); q[k] = c
        f = psub(R, f, [R.zero] * k + pscale(R, c, g))
        # psub strips; a leading coefficient that is a nonzero non-unit is caught at the next inversion
    return strip(R, q), f
def pmonic(R, f): f = strip(R, f); return pscale(R, R.inv(f[-1]), f)
def pxgcd(R, f, g):
    """monic g0 = u f + v g by Euclid; every leading coefficient met must be a unit (else ZeroDivisor)"""
    r0, r1 = strip(R, f), strip(R, g); u0, u1 = [R.one], []; v0, v1 = [], [R.one]
    while r1:
        q, r = pdivmod(R, r0, r1)
        r0, r1 = r1, r; u0, u1 = u1, psub(R, u0, pmul(R, q, u1)); v0, v1 = v1, psub(R, v0, pmul(R, q, v1))
    if not r0: return [], u0, v0
    li = R.inv(r0[-1]); return pscale(R, li, r0), pscale(R, li, u0), pscale(R, li, v0)
def pgcd(R, f, g): return pxgcd(R, f, g)[0]
def peval(R, f, x):
    r = R.zero
    for a in reversed(f): r = R.add(R.mul(r, x), a)
    return r
def pderiv(R, f): return strip(R, [R.mul(R.c(i), a) for i, a in enumerate(f)][1:])
def interp(R, vals):
    """polynomial of degree < len(vals) with values vals at 0,1,2,... (Newton; needs char 0 or char > len)"""
    d = list(vals); n = len(d); P = []; B = [R.one]
    for i in range(n):
        P = padd(R, P, pscale(R, d[0], B)); B = pmul(R, B, [R.c(-i), R.one])
        d = [R.mul(R.sub(d[j + 1], d[j]), R.c(1, i + 1)) for j in range(len(d) - 1)]
    return P


# ---------- linear algebra over R (rows are lists) ----------
def rref(R, M):
    """reduced row echelon form; a pivot is taken only if it is a unit.  If a column has nonzero entries
    below the current row but none of them is a unit, ZeroDivisor is raised: the rank would differ between
    the factors of R."""
    M = [list(r) for r in M]; r = 0; piv = []
    ncol = len(M[0]) if M else 0
    for j in range(ncol):
        cand = [i for i in range(r, len(M)) if not R.iszero(M[i][j])]
        if not cand: continue
        i = next((i for i in cand if R.isunit(M[i][j])), None)
        if i is None:
            R.inv(M[cand[0]][j])                       # raises ZeroDivisor with a factor of the modulus
            raise AssertionError('not reached')
        M[r], M[i] = M[i], M[r]; v = R.inv(M[r][j]); M[r] = [R.mul(v, x) for x in M[r]]
        for i in range(len(M)):
            if i != r and not R.iszero(M[i][j]):
                f = M[i][j]; M[i] = [R.sub(x, R.mul(f, y)) for x, y in zip(M[i], M[r])]
        piv.append(j); r += 1
    for i in range(r, len(M)): assert all(R.iszero(x) for x in M[i])
    return M[:r], piv
def rank(R, M): return len(rref(R, M)[1])
def null(R, M, n):
    """basis of {x in R^n : M x = 0}"""
    if not M: return [[R.one if i == j else R.zero for j in range(n)] for i in range(n)]
    Rr, pv = rref(R, M); out = []
    for j in range(n):
        if j in pv: continue
        v = [R.zero] * n; v[j] = R.one
        for i, q in enumerate(pv): v[q] = R.neg(Rr[i][j])
        out.append(v)
    return out
def det(R, M):
    """division-free determinant (Laplace expansion with memo over column subsets); valid in any ring"""
    n = len(M); memo = {}
    def rec(i, cols):
        if i == n: return R.one
        key = (i, cols)
        if key in memo: return memo[key]
        s = R.zero; sign = 1
        for k, j in enumerate(cols):
            a = M[i][j]
            if not R.iszero(a):
                t = R.mul(a, rec(i + 1, cols[:k] + cols[k + 1:]))
                s = R.add(s, t) if sign > 0 else R.sub(s, t)
            sign = -sign
        memo[key] = s; return s
    return rec(0, tuple(range(n)))


def split_eval(base, m, name, fn, log=None):
    """run fn(R) for R = base[x]/(m); on a ZeroDivisor of R itself, split m into the factor found and its
    cofactor and run again on both.  Returns a list of (R, fn(R)) over the final factors of m.  ZeroDivisors
    of lower levels are passed on."""
    R = Ext(base, m, name)
    try: return [(R, fn(R))]
    except ZeroDivisor as z:
        if z.ring is not R: raise
        g = pmonic(base, z.factor); h, r = pdivmod(base, m, g); assert not r
        if log: log('  splitting %s: %d = %d + %d' % (name, len(m) - 1, len(g) - 1, len(h) - 1))
        return split_eval(base, g, name, fn, log) + split_eval(base, h, name, fn, log)
