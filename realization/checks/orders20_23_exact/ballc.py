"""Balls with gradients (FLINT's arb through ballc.c), linear solver, Newton, Krawczyk, polynomials, all trees by spans. No code is shared with iv.py or the ball.py files of
the authors' programs. The library is found through the variable BALLC (path of ballc.so; default tmp/ballc.so):  cc -shared -fPIC -O2 ballc.c $(pkg-config --cflags --libs flint) -o ballc.so"""
import ctypes, os
from ctypes import c_void_p as P, c_long as L_, c_int, c_char_p, c_double
from fractions import Fraction
from math import factorial
lib = ctypes.CDLL(os.environ.get('BALLC', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'tmp', 'ballc.so')))
for n, r, a in [('x_frac', P, [c_char_p]*2), ('x_dyadic', P, [c_char_p, c_char_p, L_]), ('x_free', None, [P]), ('x_len', L_, [P]), ('x_comp', P, [P, L_]), ('x_unit', P, [P, L_, L_]), ('x_dot', P, [P, P, L_]), ('x_str', P, [P, L_, c_int]), ('x_sfree', None, [P]), ('x_prec', None, [L_]),
                ('x_solve', c_int, [P, P, L_, L_, P]), ('x_span', c_int, [P, L_, L_, c_double, c_int, P, P, P, P])]+[(s, P, [P, P]) for s in ('x_add', 'x_sub', 'x_mul', 'x_div', 'x_blow')]+[(s, P, [P]) for s in ('x_neg', 'x_sqrt', 'x_mid', 'x_rad', 'x_abs', 'x_mag', 'x_mig')]+[(s, c_int, [P]) for s in ('x_has0', 'x_is0')]+[(s, c_int, [P, P]) for s in ('x_lt', 'x_inside')]:
    f = getattr(lib, n); f.restype = r; f.argtypes = a
def setprec(b): lib.x_prec(b)
setprec(4000)
class X:
    """a ball, or a ball with a gradient"""
    __slots__ = ('p',)
    def __init__(s, p):
        if not p: raise ZeroDivisionError('ball contains 0')
        s.p = p
    def __del__(s): lib.x_free(s.p)
    def __neg__(s): return X(lib.x_neg(s.p))
    def __add__(s, o): o = R(o); return X(lib.x_add(s.p, o.p))
    __radd__ = __add__
    def __sub__(s, o): o = R(o); return X(lib.x_sub(s.p, o.p))
    def __rsub__(s, o): o = R(o); return X(lib.x_sub(o.p, s.p))
    def __mul__(s, o): o = R(o); return X(lib.x_mul(s.p, o.p))
    __rmul__ = __mul__
    def __truediv__(s, o): o = R(o); return X(lib.x_div(s.p, o.p))
    def __rtruediv__(s, o): o = R(o); return X(lib.x_div(o.p, s.p))
    def __pow__(s, n):
        r = R(1)
        for _ in range(n): r = r*s
        return r
    def __abs__(s): return X(lib.x_abs(s.p))
    def __lt__(s, o): o = R(o); return bool(lib.x_lt(s.p, o.p))
    def __gt__(s, o): o = R(o); return bool(lib.x_lt(o.p, s.p))
    def __bool__(s): raise TypeError('truth value of a ball')
    def sqrt(s): return X(lib.x_sqrt(s.p))
    def mid(s): return X(lib.x_mid(s.p))
    def rad(s): return X(lib.x_rad(s.p))
    def mag(s): return X(lib.x_mag(s.p))
    def mig(s): return X(lib.x_mig(s.p))
    def has0(s): return bool(lib.x_has0(s.p))
    def is0(s): return bool(lib.x_is0(s.p))
    def inside(s, o): return bool(lib.x_inside(s.p, o.p))
    def str(s, d=10, radius=True): q = lib.x_str(s.p, d, int(radius)); t = ctypes.cast(q, c_char_p).value.decode(); lib.x_sfree(q); return t
CACHE = {}
def R(x):
    if isinstance(x, X): return x
    if isinstance(x, float): raise TypeError('float')
    if isinstance(x, int) and -50 < x < 50 and x in CACHE: return CACHE[x]
    f = Fraction(x); r = X(lib.x_frac(str(f.numerator).encode(), str(f.denominator).encode()))
    if isinstance(x, int) and -50 < x < 50: CACHE[x] = r
    return r
def dyadic(a, b, e): return X(lib.x_dyadic(str(a).encode(), str(b).encode(), e))
def arr(v): return (P*len(v))(*[x.p for x in v])
def val(x): x = R(x); return X(lib.x_comp(x.p, 0))
def blow(m, r): m, r = R(m), R(r); return X(lib.x_blow(m.p, r.p))          # [mid(m) +- upper bound of |r|]
def chk(x):
    if R(x).has0(): raise ZeroDivisionError('ball contains 0')
def mid(x): return val(x).mid()
def small(x): return R(x).str(3, radius=False)
def dot(a, b):
    a, b = [R(x) for x in a], [R(x) for x in b]; n = min(len(a), len(b)); return X(lib.x_dot(arr(a[:n]), arr(b[:n]), n))
def biggest(V):
    """largest element of exact or nearly exact numbers (for reports only)"""
    m = R(0)
    for x in V:
        x = val(x).mag()
        if x > m: m = x
    return m
def least(V):
    m = None
    for x in V:
        x = val(x).mig()
        if m is None or x < m: m = x
    return m
def solve(M, B):
    """X with M X = B, certified: fails if a pivot contains 0"""
    n, m = len(M), len(B[0]); assert all(len(r) == n for r in M) and len(B) == n; a = [R(x) for r in M for x in r]; b = [R(x) for r in B for x in r]; out = (P*(n*m))()
    if not lib.x_solve(arr(a), arr(b), n, m, out): raise ZeroDivisionError('pivot contains 0')
    o = [X(p) for p in out]; return [o[i*m:(i+1)*m] for i in range(n)]
def solve1(M, b): return [r[0] for r in solve(M, [[x] for x in b])]
def indep(V): n = len(V); return [X(lib.x_unit(x.p, i, n)) for i, x in enumerate(V)]
def jac(F, V):
    f = [R(x) for x in F(indep(V))]; n = len(V); return [val(x) for x in f], [[X(lib.x_comp(x.p, i+1)) for i in range(n)] for x in f]
def newton(F, x, steps, log=print):
    for _ in range(steps):
        x = [mid(v) for v in x]; f, J_ = jac(F, x); d = solve1([[mid(a) for a in r] for r in J_], [mid(a) for a in f]); x = [mid(a-b) for a, b in zip(x, d)]; log('   Newton: max|F| %s  max|step| %s' % (small(biggest(f)), small(biggest(d))), flush=True)
    return x
def krawczyk(F, x0, r, log=print):
    """K = x0 - Y F(x0) + (1 - Y F'(X))(X - x0) in the interior of X = x0 + [-r,r]^n (componentwise). Returns the enclosure of the only zero in X."""
    n = len(x0); x0 = [mid(v) for v in x0]; r = R(r).mag(); BX = [blow(a, r) for a in x0]; _, J0 = jac(F, x0); Y = [[mid(a) for a in q] for q in solve([[mid(a) for a in q] for q in J0], [[int(i == j) for j in range(n)] for i in range(n)])]
    f0 = [val(a) for a in F(x0)]; _, J_ = jac(F, BX); JT = list(zip(*J_)); ball = blow(0, r); K = []; norm = R(0)
    for i in range(n):
        s = -dot(Y[i], f0); t = R(0)
        for j in range(n): e = int(i == j)-dot(Y[i], JT[j]); t = t+e.mag(); s = s+e*ball
        K.append(s); norm = t.mag() if t.mag() > norm else norm
    ok = all(k.mag() < r for k in K); log("   Krawczyk n=%d: radius %s, max|K-x0| <= %s, norm(1-YF') <= %s : %s" % (n, small(r), small(biggest(K)), small(norm), 'PASSED' if ok else 'FAILED'), flush=True)
    if not ok: raise ArithmeticError('Krawczyk test failed')
    return [a+k for a, k in zip(x0, K)]
# polynomials: coefficient lists; functionals: lists of values on the monomials
def mul(f, g): return [dot([R(f[i]) for i in range(len(f)) if 0 <= k-i < len(g)], [R(g[k-i]) for i in range(len(f)) if 0 <= k-i < len(g)]) for k in range(len(f)+len(g)-1)]
def prod(*F):
    r = [R(1)]
    for f in F: r = mul(r, f)
    return r
def lin(x): return [-x, R(1)]
def J(f): return [R(0)]+[R(a)/(i+1) for i, a in enumerate(f)]
def shift(f, k=1): return [R(0)]*k+list(f)
def comb(*S): n = max(len(f) for c, f in S); return [dot([c for c, f in S if len(f) > k], [f[k] for c, f in S if len(f) > k]) for k in range(n)]
def sh(f, x): return comb((R(1), shift(f)), (-x, f))
def pows(x, n):
    r = [R(1)]
    for _ in range(n): r.append(r[-1]*x)
    return r
def ap(nu, f): assert len(f) <= len(nu), (len(f), len(nu)); return dot(nu[:len(f)], f)
def ev(f, x):
    r = R(0)
    for a in reversed(f): r = r*x+a
    return r
def nJ(nu): return [a/(i+1) for i, a in enumerate(nu[1:])]           # f -> nu(Jf)
def ns(nu, x=0): return [b-x*a for a, b in zip(nu, nu[1:])]           # f -> nu((t-x)f)
# numerical test (midpoints): forests by spans
def spans(A, kmax, tol=-400, words=False):
    """list over k = 0..kmax of (basis of S_k as list of rows (stage vector, kappa), log2 gap)"""
    n = len(A); N = n+1; a = [mid(A[i][j]) if j < len(A[i]) else R(0) for i in range(n) for j in range(n)]; dim = (L_*(kmax+1))(); lo, hi = (c_double*(kmax+1))(), (c_double*(kmax+1))(); out = (P*((kmax+1)*N*N))(); lib.x_span(arr(a), n, kmax, tol, int(words), dim, lo, hi, out); res = []
    for k in range(kmax+1): res.append(([[X(out[k*N*N+i*N+j]) for j in range(N)] for i in range(dim[k])], hi[k], lo[k]))
    return res
def trees(A, b, p, tol=-400, log=print, words=False):
    """defects of all order conditions 1..p+1 (b u = kappa/(k+1) on S_k), on bases of the spans"""
    b = [mid(x) for x in b]; D = []
    for k, (V, hi, lo) in enumerate(spans(A, p, tol, words)): D.append(biggest([dot(b, v[:-1])-v[-1]/(k+1) for v in V])); log('     order %2d: dim S_%d = %d, largest defect %s, gap of the rank decisions 2^%d / 2^%d' % (k+1, k, len(V), small(D[-1]), hi, lo if lo > -1e8 else -999999), flush=True)
    return D
