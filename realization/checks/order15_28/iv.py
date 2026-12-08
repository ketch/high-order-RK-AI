"""Interval arithmetic with integer endpoints (own code, no library): I(a, b) = {x : a <= 2^P x <= b}.
Every operation rounds outward.  G = interval value with interval gradient (forward differentiation)."""
from fractions import Fraction
import math
P = 1600
class I:
    __slots__ = ('a', 'b')
    def __init__(s, a, b): s.a, s.b = a, b
    def __neg__(s): return I(-s.b, -s.a)
    def __add__(s, o):
        if isinstance(o, G): return NotImplemented
        if not isinstance(o, I): o = iv(o)
        return I(s.a+o.a, s.b+o.b)
    __radd__ = __add__
    def __sub__(s, o):
        if isinstance(o, G): return NotImplemented
        if not isinstance(o, I): o = iv(o)
        return I(s.a-o.b, s.b-o.a)
    def __rsub__(s, o): return iv(o)-s
    def __mul__(s, o):
        if isinstance(o, G): return NotImplemented
        if not isinstance(o, I): o = iv(o)
        a, b, c, d = s.a, s.b, o.a, o.b
        if a == b == 0 or c == d == 0: return ZERO
        p = (a*c, a*d, b*c, b*d); return I(min(p) >> P, -((-max(p)) >> P))       # floor, ceiling
    __rmul__ = __mul__
    def __truediv__(s, o):
        if isinstance(o, G): return NotImplemented
        if not isinstance(o, I): o = iv(o)
        c, d = o.a, o.b
        if c <= 0 <= d: raise ZeroDivisionError('divisor interval contains 0')
        a, b = s.a << P, s.b << P
        return I(min(a//c, a//d, b//c, b//d), max(-((-a)//c), -((-a)//d), -((-b)//c), -((-b)//d)))
    def __rtruediv__(s, o): return iv(o)/s
    def has0(s): return s.a <= 0 <= s.b
    def mid(s): m = (s.a+s.b) >> 1; return I(m, m)
    def mag(s): return max(abs(s.a), abs(s.b))
    def mig(s): return 0 if s.has0() else min(abs(s.a), abs(s.b))
    def rad(s): return (s.b-s.a+1) >> 1
ZERO = I(0, 0)
def iv(x):
    """enclosure of an int, Fraction or decimal string"""
    if isinstance(x, I): return x
    if isinstance(x, int): return I(x << P, x << P)
    if isinstance(x, float): raise TypeError('float')
    x = Fraction(x); n = x.numerator << P; q = n//x.denominator; return I(q, q if q*x.denominator == n else q+1)
def ten(n):
    """integer in units 2^-P -> decimal magnitude, for printing only"""
    if n == 0: return '0'
    k = max(0, abs(n).bit_length()-60); l = math.log10(abs(n) >> k)+(k-P)*math.log10(2); e = math.floor(l); return '%s%.2fe%d' % ('-' if n < 0 else '', 10**(l-e), e)
def show(x): x = val(x); return '[%s +- %s]' % (ten((x.a+x.b) >> 1), ten(x.rad()))
class G:
    __slots__ = ('v', 'g')
    def __init__(s, v, g): s.v, s.g = v, g
    def __neg__(s): return G(-s.v, [-a for a in s.g])
    def __add__(s, o): return G(s.v+o.v, [a+b for a, b in zip(s.g, o.g)]) if isinstance(o, G) else G(s.v+o, s.g)
    __radd__ = __add__
    def __sub__(s, o): return G(s.v-o.v, [a-b for a, b in zip(s.g, o.g)]) if isinstance(o, G) else G(s.v-o, s.g)
    def __rsub__(s, o): return (-s)+o
    def __mul__(s, o):
        if isinstance(o, G): return G(s.v*o.v, [s.v*b+a*o.v for a, b in zip(s.g, o.g)])
        o = iv(o)
        if o.a == 0 == o.b: return ZERO
        return G(s.v*o, [a*o for a in s.g])
    __rmul__ = __mul__
    def __truediv__(s, o):
        if isinstance(o, G): q = s.v/o.v; return G(q, [(a-q*b)/o.v for a, b in zip(s.g, o.g)])
        o = iv(o); return G(s.v/o, [a/o for a in s.g])
    def __rtruediv__(s, o):
        o = iv(o)
        if o.a == 0 == o.b: return ZERO
        q = o/s.v; return G(q, [-(q*b)/s.v for b in s.g])
def val(x): return x.v if isinstance(x, G) else iv(x)
def exact0(x): return isinstance(x, I) and x.a == 0 == x.b
def independent(X): n = len(X); return [G(x, [iv(int(i == j)) for j in range(n)]) for i, x in enumerate(X)]
def solve(M, R):
    """X with M X = R (lists of rows).  Elimination with row pivoting; no exception means: every matrix in the enclosure M is regular."""
    n = len(M); assert all(len(r) == n for r in M); T = [list(p)+list(q) for p, q in zip(M, R)]; w = len(T[0])
    for c in range(n):
        k = max(range(c, n), key=lambda i: val(T[i][c]).mig()); T[c], T[k] = T[k], T[c]; p = T[c][c]
        for j in range(c+1, w): T[c][j] = T[c][j]/p
        for i in range(n):
            q = T[i][c]
            if i == c or exact0(q): continue
            for j in range(c+1, w): T[i][j] = T[i][j]-q*T[c][j]
    return [r[n:] for r in T]
def det(M):
    M = [list(r) for r in M]; n = len(M); r = iv(1)
    for a in range(n):
        i = max(range(a, n), key=lambda i: M[i][a].mig())
        if i != a: M[a], M[i] = M[i], M[a]; r = -r
        p = M[a][a]; r = r*p
        for i in range(a+1, n):
            q = M[i][a]/p
            for j in range(a+1, n): M[i][j] = M[i][j]-q*M[a][j]
    return r
def newton(F, x, steps):
    for _ in range(steps):
        x = [v.mid() for v in x]; f = F(independent(x)); d = solve([[g.mid() for g in q.g] for q in f], [[q.v.mid()] for q in f]); x = [(a-b[0]).mid() for a, b in zip(x, d)]
        print('  Newton: max|F| %s, max|step| %s' % (ten(max(q.v.mag() for q in f)), ten(max(b[0].mag() for b in d))), flush=True)
    return x
def krawczyk(F, x0, r):
    """F: rational functions.  K = x0 - Y F(x0) + (1 - Y F'(X))(X - x0), X = x0 + [-r,r]^n.  K in the interior of X proves that X contains
    exactly one zero, that the zero is in K, and that F' is regular on X.  Returns (verdict, K)."""
    n = len(x0); x0 = [v.mid() for v in x0]; X = [I(v.a-r, v.b+r) for v in x0]; E = [[iv(int(i == j)) for j in range(n)] for i in range(n)]
    Y = [[e.mid() for e in q] for q in solve([[e.mid() for e in f.g] for f in F(independent(x0))], E)]; f0 = [val(f) for f in F(x0)]; J = [f.g for f in F(independent(X))]; K = []; box = I(-r, r)
    contraction = 0
    for i in range(n):
        s = x0[i]-sum((Y[i][k]*f0[k] for k in range(n)), ZERO); c = 0
        for j in range(n): e = E[i][j]-sum((Y[i][k]*J[k][j] for k in range(n)), ZERO); c += e.mag(); s = s+e*box
        K.append(s); contraction = max(contraction, c)
    ok = all(x.a < k.a and k.b < x.b for k, x in zip(K, X)); empty = any(k.b < x.a or x.b < k.a for k, x in zip(K, X))
    v = 'PASSED' if ok else 'NO ZERO IN THE BOX' if empty else 'undecided'
    print('  Krawczyk: box radius %s; image radius <= %s; norm of 1-YF\' <= %s; max|Y F(x0)| <= %s: %s' % (ten(r), ten(max(k.rad() for k in K)), ten(contraction), ten(max((k-x).mid().mag() for k, x in zip(K, x0))), v), flush=True)
    return v, K
