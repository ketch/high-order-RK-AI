"""Interval arithmetic with midpoint and radius on Python integers, with optional gradients.  Own code, no library.

Num(m, r) is the set of all real x with |x - m/2^P| <= r/2^P.  Num(m, r, g) also carries a list g of enclosures of the partial
derivatives.  Every operation returns an enclosure of all exact results for all members of the operands.
Constants may be int or Fraction (never float)."""
from fractions import Fraction
import math
P = 1500
ONE = 1 << P


class Num:
    __slots__ = ('m', 'r', 'g')

    def __init__(self, m, r=0, g=None):
        self.m, self.r, self.g = m, r, g

    # --- tests and parts ---
    def has0(self): return abs(self.m) <= self.r
    def is0(self): return self.m == 0 and self.r == 0 and (self.g is None or all(x.m == 0 and x.r == 0 for x in self.g))
    def mid(self): return Num(self.m)
    def plain(self): return Num(self.m, self.r)
    def mag(self): return abs(self.m)+self.r                 # upper bound of |x|, units 2^-P
    def mig(self): return max(0, abs(self.m)-self.r)         # lower bound of |x|, units 2^-P
    def __float__(self): return ratio(self.m)

    # --- arithmetic ---
    def __neg__(self): return Num(-self.m, self.r, None if self.g is None else [-x for x in self.g])

    def __add__(self, o):
        if not isinstance(o, Num): o = num(o)
        if self.g is None: g = o.g
        elif o.g is None: g = self.g
        else: g = [Num(x.m+y.m, x.r+y.r) for x, y in zip(self.g, o.g)]
        return Num(self.m+o.m, self.r+o.r, g)
    __radd__ = __add__

    def __sub__(self, o): return self+(-o)
    def __rsub__(self, o): return (-self)+o

    def __mul__(self, o):
        if isinstance(o, int): return Num(self.m*o, self.r*abs(o), None if self.g is None else [Num(x.m*o, x.r*abs(o)) for x in self.g])
        if not isinstance(o, Num): o = num(o)
        m, r = _mul(self.m, self.r, o.m, o.r)
        if self.g is None and o.g is None: return Num(m, r)
        if self.g is None: self, o = o, self
        if o.g is None: g = [Num(*_mul(x.m, x.r, o.m, o.r)) for x in self.g]
        else:
            g = []
            for x, y in zip(self.g, o.g):
                a, b = _mul(x.m, x.r, o.m, o.r); c, d = _mul(y.m, y.r, self.m, self.r); g.append(Num(a+c, b+d))
        return Num(m, r, g)
    __rmul__ = __mul__

    def inv(self):
        a = abs(self.m)
        if a <= self.r: raise ZeroDivisionError('the divisor interval contains 0')
        # |1/x - 1/m| <= r/(a(a-r)) in units; floor division of the midpoint: error < 1 unit
        q = Num((ONE*ONE)//self.m, ((self.r << (2*P))//(a*(a-self.r)))+2)
        if self.g is not None:
            s = -(q*q); q.g = [Num(*_mul(x.m, x.r, s.m, s.r)) for x in self.g]
        return q

    def __truediv__(self, o):
        if not isinstance(o, Num): return self*(Fraction(1)/o)
        return self*o.inv()
    def __rtruediv__(self, o): return self.inv()*o


def _mul(a, ra, b, rb):
    if (a == 0 and ra == 0) or (b == 0 and rb == 0): return 0, 0
    return (a*b) >> P, ((abs(a)*rb+abs(b)*ra+ra*rb) >> P)+2  # >> is floor: each shift errs by less than 1 unit


def num(x):
    if isinstance(x, Num): return x
    if isinstance(x, int): return Num(x << P)
    if not isinstance(x, Fraction): raise TypeError(type(x))
    n = x.numerator << P; q, rest = divmod(n, x.denominator); return Num(q, 1 if rest else 0)


ZERO, UNIT = num(0), num(1)


def ratio(n):
    """integer in units 2^-P -> float"""
    k = max(0, abs(n).bit_length()-64); return math.ldexp(n >> k, k-P) if n else 0.0


def sci(n):
    """decimal magnitude of an integer in units 2^-P, also below the range of floats"""
    if n == 0: return '0'
    k = max(0, abs(n).bit_length()-64); e = math.log10(abs(n) >> k)+(k-P)*math.log10(2); f = math.floor(e); return '%s%.2fe%d' % ('-' if n < 0 else '', 10**(e-f), f)


def variables(xs):
    n = len(xs); return [Num(x.m, x.r, [UNIT if i == j else ZERO for j in range(n)]) for i, x in enumerate(xs)]


def total(it):
    s = ZERO
    for x in it: s = s+x
    return s


def solve(M, R):
    """X with M X = R.  Gauss-Jordan elimination; a pivot whose interval contains 0 raises.  So success proves that every matrix in M is regular."""
    n = len(M); T = [[num(x) for x in a]+[num(x) for x in b] for a, b in zip(M, R)]; assert all(len(a) == n for a in M); w = len(T[0])
    for c in range(n):
        k = max(range(c, n), key=lambda i: abs(T[i][c].m)); T[c], T[k] = T[k], T[c]; q = T[c][c].inv()
        for j in range(c+1, w): T[c][j] = T[c][j]*q
        for i in range(n):
            f = T[i][c]
            if i != c and not f.is0():
                for j in range(c+1, w): T[i][j] = T[i][j]-f*T[c][j]
    return [row[n:] for row in T]


def determinant(M):
    """product of the pivots (with sign); raises if a pivot interval contains 0, so a returned value excludes 0"""
    T = [list(r) for r in M]; n = len(T); d = UNIT
    for c in range(n):
        k = max(range(c, n), key=lambda i: abs(T[i][c].m))
        if k != c: T[c], T[k] = T[k], T[c]; d = -d
        d = d*T[c][c]; q = T[c][c].inv()
        for i in range(c+1, n):
            f = T[i][c]*q
            for j in range(c+1, n): T[i][j] = T[i][j]-f*T[c][j]
    return d


def newton(F, x, steps, log):
    for _ in range(steps):
        x = [v.mid() for v in x]; f = F(variables(x)); n = len(x); assert len(f) == n
        d = solve([[g.mid() for g in v.g] for v in f], [[v.mid()] for v in f]); x = [(a-b[0]).mid() for a, b in zip(x, d)]
        log('  Newton: max|F| %s, max|dx| %s' % (sci(max(abs(v.m) for v in f)), sci(max(abs(b[0].m) for b in d))))
    return x


def krawczyk(F, x, rad, log):
    """Krawczyk's operator K(X) = x - Y F(x) + (I - Y F'(X))(X - x) on the box X with center x and radius rad (units 2^-P).
    K(X) in the interior of X proves: for every admissible value of the parameters of F there is exactly one zero in X, it lies in K(X), and F' is regular on X.
    Returns (verdict, K)."""
    n = len(x); x = [v.mid() for v in x]; J = [v.g for v in F(variables(x))]
    Y = [[v.mid() for v in r] for r in solve([[v.mid() for v in r] for r in J], [[UNIT if i == j else ZERO for j in range(n)] for i in range(n)])]
    X = [Num(v.m, rad) for v in x]; f = [v.plain() for v in F(x)]; J = [v.g for v in F(variables(X))]; K = []
    for i in range(n):
        s = x[i]-total(Y[i][k]*f[k] for k in range(n))
        for j in range(n): s = s+((UNIT if i == j else ZERO)-total(Y[i][k]*J[k][j] for k in range(n)))*Num(0, rad)
        K.append(s)
    inside = all(abs(k.m-v.m)+k.r < rad for k, v in zip(K, x)); apart = any(abs(k.m-v.m) > k.r+rad for k, v in zip(K, x))
    verdict = 'PASSED' if inside else 'NO ZERO IN THE BOX' if apart else 'undecided'
    log('  Krawczyk: %d unknowns, box radius %s, largest image radius %s, largest shift of the center %s: %s' % (n, sci(rad), sci(max(k.r for k in K)), sci(max(abs(k.m-v.m) for k, v in zip(K, x))), verdict))
    return verdict, K
