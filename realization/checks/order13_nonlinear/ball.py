"""Ball arithmetic on Python integers (own code, no library).  B(m, r) = all real x with |x - m 2^-P| <= r 2^-P.
Every operation returns a ball that contains all exact results.  D = value and gradient (forward differentiation)."""
from fractions import Fraction
P = 1600
ONE = 1 << P
class B:
    __slots__ = ('m', 'r')
    def __init__(s, m, r=0): s.m, s.r = m, r
    def __add__(s, o):
        if isinstance(o, D): return NotImplemented
        if not isinstance(o, B): o = Q(o)
        return B(s.m+o.m, s.r+o.r)
    __radd__ = __add__
    def __neg__(s): return B(-s.m, s.r)
    def __sub__(s, o):
        if isinstance(o, D): return NotImplemented
        if not isinstance(o, B): o = Q(o)
        return B(s.m-o.m, s.r+o.r)
    def __rsub__(s, o): return Q(o)-s
    def __mul__(s, o):
        if isinstance(o, D): return NotImplemented
        if isinstance(o, int): return B(s.m*o, s.r*abs(o))
        if not isinstance(o, B): o = Q(o)
        if (s.m == 0 and s.r == 0) or (o.m == 0 and o.r == 0): return B(0)
        e = abs(s.m)*o.r+abs(o.m)*s.r+s.r*o.r
        return B((s.m*o.m) >> P, (e >> P)+2)                 # floor: error < 1 unit; e rounded up: +1
    __rmul__ = __mul__
    def __truediv__(s, o):
        if isinstance(o, D): return NotImplemented
        if not isinstance(o, B): o = Q(o)
        a = abs(o.m)
        if a <= o.r: raise ZeroDivisionError('divisor ball contains 0')
        if s.m == 0 and s.r == 0: return B(0)
        e = (s.r*a+abs(s.m)*o.r) << P                        # |x/y - m1/m2| <= (r1|m2|+|m1|r2)/(|m2|(|m2|-r2))
        return B((s.m << P)//o.m, e//(a*(a-o.r))+2)
    def __rtruediv__(s, o): return Q(o)/s
    def has0(s): return abs(s.m) <= s.r
    def mid(s): return B(s.m)
    def mag(s): return abs(s.m)+s.r
    def inside(s, o): return abs(s.m-o.m)+s.r < o.r           # interior
    def disjoint(s, o): return abs(s.m-o.m) > s.r+o.r
def Q(x):
    """enclosure of an int, Fraction or decimal string"""
    if isinstance(x, B): return x
    if isinstance(x, int): return B(x << P)
    if isinstance(x, float): raise TypeError('float')
    x = Fraction(x); n = x.numerator << P; return B(n//x.denominator, 0 if n % x.denominator == 0 else 1)
def lg(n):
    """integer (units 2^-P) -> printable decimal magnitude"""
    if n == 0: return '0'
    import math
    k = max(0, abs(n).bit_length()-60); l = math.log10(abs(n) >> k)+(k-P)*math.log10(2); e = math.floor(l); return '%s%.2fe%d' % ('-' if n < 0 else '', 10**(l-e), e)
def show(x): x = val(x); return '[%s +/- %s]' % (lg(x.m), lg(x.r))
class D:
    __slots__ = ('v', 'g')
    def __init__(s, v, g): s.v, s.g = v, g
    def __add__(s, o): return D(s.v+o.v, [a+b for a, b in zip(s.g, o.g)]) if isinstance(o, D) else D(s.v+o, s.g)
    __radd__ = __add__
    def __neg__(s): return D(-s.v, [-a for a in s.g])
    def __sub__(s, o): return D(s.v-o.v, [a-b for a, b in zip(s.g, o.g)]) if isinstance(o, D) else D(s.v-o, s.g)
    def __rsub__(s, o): return (-s)+o
    def __mul__(s, o): return D(s.v*o.v, [s.v*b+a*o.v for a, b in zip(s.g, o.g)]) if isinstance(o, D) else D(s.v*o, [a*o for a in s.g])
    __rmul__ = __mul__
    def __truediv__(s, o):
        if not isinstance(o, D): return D(s.v/o, [a/o for a in s.g])
        q = s.v/o.v; return D(q, [(a-q*b)/o.v for a, b in zip(s.g, o.g)])
    def __rtruediv__(s, o): q = o/s.v; return D(q, [-(q*b)/s.v for b in s.g])
def val(x): return x.v if isinstance(x, D) else Q(x)
def variables(X): n = len(X); return [D(x, [Q(int(i == j)) for j in range(n)]) for i, x in enumerate(X)]
def solve(M, R):
    """M X = R (R: matrix, list of rows) by elimination, pivot = largest midpoint.  Success proves that M is regular
    for every matrix in the enclosure (no pivot ball contains 0)."""
    n = len(M); M = [list(a)+list(b) for a, b in zip(M, R)]; w = len(M[0])
    for c in range(n):
        k = max(range(c, n), key=lambda i: abs(val(M[i][c]).m)); M[c], M[k] = M[k], M[c]
        p = M[c][c]; M[c] = [None]*(c+1)+[x/p for x in M[c][c+1:]]
        for i in range(n):
            if i != c:
                q = M[i][c]
                if val(q).m == 0 and val(q).r == 0 and not isinstance(q, D): continue
                M[i] = [None]*(c+1)+[M[i][j]-q*M[c][j] for j in range(c+1, w)]
    return [row[n:] for row in M]
def krawczyk(F, x0, radius, log=print, must=True):
    """F: list of numbers -> list of numbers (rational operations only).  Returns an enclosure of the unique zero in the box."""
    n = len(x0); x0 = [x.mid() for x in x0]
    J0 = [f.g for f in F(variables(x0))]
    Y = [[e.mid() for e in r] for r in solve([[e.mid() for e in r] for r in J0], [[Q(int(i == j)) for j in range(n)] for i in range(n)])]
    X = [B(x.m, radius) for x in x0]
    f0 = [val(f) for f in F(x0)]; JX = [f.g for f in F(variables(X))]
    K = []
    for i in range(n):
        s = x0[i]-sum((Y[i][k]*f0[k] for k in range(n)), Q(0))
        for j in range(n):
            e = Q(int(i == j))-sum((Y[i][k]*JX[k][j] for k in range(n)), Q(0)); s = s+e*B(0, radius)
        K.append(s)
    ok = all(k.inside(x) for k, x in zip(K, X)); dis = any(k.disjoint(x) for k, x in zip(K, X))
    log('  Krawczyk: box radius %s, largest image radius %s, largest shift %s: %s' % (lg(radius), lg(max(k.r for k in K)), lg(max(abs(k.m-x.m) for k, x in zip(K, X))), 'PASSED' if ok else 'failed; box contains no zero' if dis else 'failed'))
    if must and not ok: raise ArithmeticError('Krawczyk test failed')
    return K if ok else None
def newton(F, x, steps, log=print):
    for _ in range(steps):
        x = [e.mid() for e in x]; f = F(variables(x)); d = solve([[g.mid() for g in q.g] for q in f], [[q.v.mid()] for q in f])
        x = [a-b[0] for a, b in zip(x, d)]; log('  Newton: |F| %s, |dx| %s' % (lg(max(abs(q.v.m) for q in f)), lg(max(abs(b[0].m) for b in d))))
    return [e.mid() for e in x]
