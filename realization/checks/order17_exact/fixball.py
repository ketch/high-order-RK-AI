"""Balls in fixed point, pure Python integers: (m, r) = {x : |2^P x - m| <= r}. Own code; nothing is shared with iv.py (endpoints) or with flint.
D: value with a sparse gradient (dictionary). Linear solver, Newton, Krawczyk, polynomials (coefficient lists), B(g,f) = int_0^1 g(1-t) f(t) dt."""
from fractions import Fraction
from math import factorial, isqrt, log10, floor
P = 1700
class Ball:
    __slots__ = ('m', 'r')
    def __init__(s, m, r=0): s.m, s.r = m, r
    def __neg__(s): return Ball(-s.m, s.r)
    def __add__(s, o):
        if isinstance(o, D): return NotImplemented
        o = R(o); return Ball(s.m+o.m, s.r+o.r)
    __radd__ = __add__
    def __sub__(s, o):
        if isinstance(o, D): return NotImplemented
        o = R(o); return Ball(s.m-o.m, s.r+o.r)
    def __rsub__(s, o): return R(o)-s
    def __mul__(s, o):
        if isinstance(o, D): return NotImplemented
        o = R(o); a, p, b, q = s.m, s.r, o.m, o.r
        if a == p == 0 or b == q == 0: return ZERO
        return Ball(a*b >> P, (((abs(a)+p)*q+abs(b)*p) >> P)+2)          # |xy-ab| <= |a|q+|b|p+pq; two units for the two floors
    __rmul__ = __mul__
    def inv(s):
        a, p = abs(s.m), s.r
        if a <= p: raise ZeroDivisionError('ball contains 0')
        return Ball((1 << 2*P)//s.m, (p << 2*P)//(a*(a-p))+2)              # |1/x-1/m| <= r/(|m|(|m|-r))
    def __truediv__(s, o):
        if isinstance(o, D): return NotImplemented
        return s*R(o).inv()
    def __rtruediv__(s, o): return R(o)*s.inv()
    def has0(s): return abs(s.m) <= s.r
    def mid(s): return Ball(s.m)
    def up(s): return abs(s.m)+s.r
    def low(s): return max(0, abs(s.m)-s.r)
    def sqrt(s):
        lo, hi = s.m-s.r, s.m+s.r; assert lo > 0; a, b = isqrt(lo << P), isqrt(hi << P)+1; return Ball((a+b) >> 1, ((b-a) >> 1)+1)
    def __str__(s): return '%s +- %s' % (dec(s.m, 12), dec(s.r, 2))
def dec(n, k=3):
    if n == 0: return '0'
    e = max(0, abs(n).bit_length()-80); l = log10(abs(n) >> e)+(e-P)*log10(2); x = floor(l); f = '%.*f' % (k-1, 10**(l-x)); return '%s%se%d' % ('-' if n < 0 else '', f, x)
def decimals(x, k):
    """k significant digits of the midpoint"""
    if x.m == 0: return '0'
    n = abs(x.m); l = floor(n.bit_length()*log10(2)-P*log10(2)); s = k-l; q = (n*10**s >> P) if s >= 0 else (n >> P)//10**-s; t = str(q); return '%s%s.%se%d' % ('-' if x.m < 0 else '', t[0], t[1:], len(t)-1-s)
ZERO = Ball(0)
def R(x):
    if isinstance(x, (Ball, D)): return x
    if isinstance(x, int): return Ball(x << P)
    if isinstance(x, float): raise TypeError('float')
    x = Fraction(x); n = x.numerator << P; return Ball(n//x.denominator, 0 if n % x.denominator == 0 else 1)
class D:
    __slots__ = ('v', 'g')
    def __init__(s, v, g): s.v, s.g = v, g
    def __neg__(s): return D(-s.v, {k: -a for k, a in s.g.items()})
    def __add__(s, o):
        if not isinstance(o, D): return D(s.v+R(o), s.g)
        g = dict(s.g)
        for k, a in o.g.items(): g[k] = g[k]+a if k in g else a
        return D(s.v+o.v, g)
    __radd__ = __add__
    def __sub__(s, o): return s+(-o if isinstance(o, (D, Ball)) else -R(o))
    def __rsub__(s, o): return (-s)+o
    def __mul__(s, o):
        if not isinstance(o, D):
            o = R(o); return ZERO if o.m == o.r == 0 else D(s.v*o, {k: a*o for k, a in s.g.items()})
        g = {k: a*o.v for k, a in s.g.items()}
        for k, a in o.g.items(): t = a*s.v; g[k] = g[k]+t if k in g else t
        return D(s.v*o.v, g)
    __rmul__ = __mul__
    def inv(s): i = s.v.inv(); m = -(i*i); return D(i, {k: m*a for k, a in s.g.items()})
    def __truediv__(s, o): return s*(o.inv() if isinstance(o, D) else R(o).inv())
    def __rtruediv__(s, o): return s.inv()*o
ONE = R(1)
def val(x): return x.v if isinstance(x, D) else R(x)
def chk(x):
    if val(x).has0(): raise ZeroDivisionError('ball contains 0')
    return x
def dot(a, b):
    s = ZERO
    for x, y in zip(a, b): s = s+R(x)*R(y)
    return s
def solve(M, B):
    """X with M X = B. Every pivot excludes 0, so every matrix in the enclosure is regular."""
    n = len(M); T = [[R(x) for x in r]+[R(x) for x in q] for r, q in zip(M, B)]; w = len(T[0]); assert len(T) == n and all(len(r) == n for r in M)
    for c in range(n):
        k = max(range(c, n), key=lambda i: val(T[i][c]).low()); T[c], T[k] = T[k], T[c]; ip = 1/chk(T[c][c]); T[c] = T[c][:c+1]+[x*ip for x in T[c][c+1:]]
        for i in range(n):
            q = T[i][c]
            if i == c or (isinstance(q, Ball) and q.m == q.r == 0): continue
            for j in range(c+1, w): T[i][j] = T[i][j]-q*T[c][j]
    return [r[n:] for r in T]
def solve1(M, v): return [r[0] for r in solve(M, [[x] for x in v])]
def lsq(M, v):
    """least squares by normal equations, midpoints only: start values"""
    M = [[val(x).mid() for x in r] for r in M]; v = [val(x).mid() for x in v]; n = len(M[0])
    x = solve1([[dot([r[i] for r in M], [r[j] for r in M]) for j in range(n)] for i in range(n)], [dot([r[i] for r in M], v) for i in range(n)]); return [a.mid() for a in x], max(abs((dot(r, x)-b).m) for r, b in zip(M, v))
def jac(F, X):
    f = F([D(x, {i: ONE}) for i, x in enumerate(X)]); n = len(X); return [val(q) for q in f], [[q.g.get(j, ZERO) if isinstance(q, D) else ZERO for j in range(n)] for q in f]
def newton(F, x, steps):
    for _ in range(steps):
        x = [val(v).mid() for v in x]; f, J = jac(F, x); d = solve1([[a.mid() for a in r] for r in J], [a.mid() for a in f]); x = [(a-b).mid() for a, b in zip(x, d)]
        print('   Newton: max|F| %s, max|step| %s' % (dec(max(a.up() for a in f)), dec(max(b.up() for b in d))), flush=True)
    return x
def krawczyk(F, x0, r, quiet=False):
    """K = x0 - Y F(x0) + (1 - Y F'(X))(X - x0) in the interior of X = x0 + [-r,r]^n. F may contain further enclosures: then the test is uniform in them."""
    n = len(x0); x0 = [val(v).mid() for v in x0]; r = R(r).m; X = [Ball(a.m, r) for a in x0]; _, J0 = jac(F, x0)
    Y = [[a.mid() for a in q] for q in solve([[a.mid() for a in q] for q in J0], [[int(i == j) for j in range(n)] for i in range(n)])]
    f0 = [val(a) for a in F(x0)]; _, J = jac(F, X); cols = [[(k, J[k][j]) for k in range(n) if J[k][j].m or J[k][j].r] for j in range(n)]; K = []; norm = 0; assert len(f0) == n
    for i in range(n):
        s = -dot(Y[i], f0); t = 0
        for j in range(n):
            e = R(int(i == j))
            for k, a in cols[j]: e = e-Y[i][k]*a
            t += e.up(); s = s+e*Ball(0, r)
        K.append(s); norm = max(norm, t)
    ok = all(k.up() < r for k in K); off = any(k.low() > r for k in K)
    if not quiet: print("   Krawczyk n=%d: radius %s, max|K-x0| <= %s, norm(1-YF') <= %s: %s" % (n, dec(r), dec(max(k.up() for k in K)), dec(norm), 'PASSED' if ok else 'FAILED (image and box disjoint: no zero)' if off else 'FAILED'), flush=True)
    if not ok: raise ArithmeticError('Krawczyk test failed')
    return [a+k for a, k in zip(x0, K)]
def rank_ge(M, n):
    """certifies rank >= n: rows scaled to maximum 1, minor chosen with the midpoints, determinant as a ball"""
    M = [[val(x) for x in r] for r in M]; M = [r for r in M if max(x.up() for x in r) > R('1e-60').m]; S = [R(1)/max((x for x in r), key=lambda x: abs(x.m)).mid() for r in M]; M = [[x*s for x in r] for r, s in zip(M, S)]
    W = [[x.mid() for x in r] for r in M]; rows, cols = [], []
    for _ in range(n):
        i, j = max(((i, j) for i in range(len(W)) if i not in rows for j in range(len(W[0])) if j not in cols), key=lambda p: abs(W[p[0]][p[1]].m)); rows.append(i); cols.append(j); p = W[i][j]
        for k in range(len(W)):
            if k not in rows: q = W[k][j]/p; W[k] = [(a-q*b).mid() for a, b in zip(W[k], W[i])]
    A = [[M[i][j] for j in cols] for i in rows]; d = ONE
    for a in range(n):
        p = chk(A[a][a]); d = d*p
        for i in range(a+1, n): q = A[i][a]/p; A[i] = [x-q*y for x, y in zip(A[i], A[a])]
    chk(d); return str(d)
# polynomials
def mul(f, g):
    r = [ZERO]*(len(f)+len(g)-1)
    for i, a in enumerate(f):
        for j, b in enumerate(g): r[i+j] = r[i+j]+R(a)*R(b)
    return r
def prod(*F):
    r = [ONE]
    for f in F: r = mul(r, f)
    return r
def lin(x): return [-x, ONE]
def J(f): return [ZERO]+[R(a)*R(Fraction(1, i+1)) for i, a in enumerate(f)]
def dif(f): return [R(a)*i for i, a in enumerate(f)][1:]
def ev(f, x):
    r = ZERO
    for a in reversed(f): r = r*x+a
    return r
def comb(*S):
    n = max(len(f) for c, f in S); return [dot([c for c, f in S if len(f) > k], [f[k] for c, f in S if len(f) > k]) for k in range(n)]
def shift(f, k=1): return [ZERO]*k+list(f)
def pows(x, n):
    r = [ONE]
    for _ in range(n): r.append(r[-1]*x)
    return r
BETA = [[Fraction(factorial(i)*factorial(j), factorial(i+j+1)) for j in range(20)] for i in range(20)]
def B(g, f): return dot(g, [dot(f, BETA[i]) for i in range(len(g))])
