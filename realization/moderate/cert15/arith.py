"""Number types used by build.py and certify.py (no library needed).
I: interval [lo, hi] * 2^-P with integers lo <= hi; sums are exact, products and quotients are rounded outward.
D: value and gradient (forward differentiation) over any number type.   Fp(p): integers modulo a prime p."""
from fractions import Fraction
P = 1000

class I:
    __slots__ = ('lo', 'hi')
    def __init__(s, lo, hi=None):
        s.lo = lo; s.hi = lo if hi is None else hi
        if s.lo > s.hi: raise ValueError('empty interval')
    @staticmethod
    def of(x):
        if isinstance(x, I): return x
        if isinstance(x, int): return I(x << P)
        if isinstance(x, Fraction): n = x.numerator << P; return I(n // x.denominator, -((-n) // x.denominator))
        raise TypeError(type(x))
    def __add__(s, o):
        if isinstance(o, D): return NotImplemented
        o = I.of(o); return I(s.lo + o.lo, s.hi + o.hi)
    __radd__ = __add__
    def __neg__(s): return I(-s.hi, -s.lo)
    def __sub__(s, o):
        if isinstance(o, D): return NotImplemented
        o = I.of(o); return I(s.lo - o.hi, s.hi - o.lo)
    def __rsub__(s, o): return I.of(o) - s
    def __mul__(s, o):
        if isinstance(o, D): return NotImplemented
        o = I.of(o); q = (s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi); return I(min(q) >> P, -((-max(q)) >> P))
    __rmul__ = __mul__
    def __truediv__(s, o):
        if isinstance(o, D): return NotImplemented
        o = I.of(o)
        if o.lo <= 0 <= o.hi: raise ZeroDivisionError('the divisor interval contains 0')
        q = [(a << P, b) for a in (s.lo, s.hi) for b in (o.lo, o.hi)]; return I(min(a // b for a, b in q), max(-((-a) // b) for a, b in q))
    def __rtruediv__(s, o): return I.of(o) / s
    def has0(s): return s.lo <= 0 <= s.hi
    def size(s):
        """used for the choice of pivots and for printing only"""
        return abs(s.lo + s.hi)
    def low(s):
        """lower bound of the absolute value"""
        return 0 if s.has0() else min(abs(s.lo), abs(s.hi))

def flo(n, e=0):
    """float near n * 2^-(P+e), for printing only"""
    s = -1 if n < 0 else 1; n = abs(n); k = max(0, n.bit_length() - 60); x = k - P - e
    return s * float(n >> k) * 2.0 ** x if x > -1070 else 0.0
def mid(x): return flo(x.lo + x.hi, 1)
def rad(x): return flo(x.hi - x.lo, 1)

class D:
    __slots__ = ('v', 'g')
    def __init__(s, v, g): s.v, s.g = v, g
    def __add__(s, o): return D(s.v + o.v, [a + b for a, b in zip(s.g, o.g)]) if isinstance(o, D) else D(s.v + o, s.g)
    __radd__ = __add__
    def __neg__(s): return D(-s.v, [-a for a in s.g])
    def __sub__(s, o): return s + (-o)
    def __rsub__(s, o): return (-s) + o
    def __mul__(s, o): return D(s.v * o.v, [s.v * b + a * o.v for a, b in zip(s.g, o.g)]) if isinstance(o, D) else D(s.v * o, [a * o for a in s.g])
    __rmul__ = __mul__

def Fp(p):
    class F:
        __slots__ = ('n',)
        def __init__(s, n): s.n = n % p
        @staticmethod
        def of(x):
            if isinstance(x, F): return x
            if isinstance(x, int): return F(x)
            if isinstance(x, Fraction): return F(x.numerator * pow(x.denominator, -1, p))
            raise TypeError(type(x))
        def __add__(s, o): return F(s.n + F.of(o).n)
        __radd__ = __add__
        def __neg__(s): return F(-s.n)
        def __sub__(s, o): return F(s.n - F.of(o).n)
        def __rsub__(s, o): return F(F.of(o).n - s.n)
        def __mul__(s, o): return F(s.n * F.of(o).n)
        __rmul__ = __mul__
        def __truediv__(s, o):
            o = F.of(o)
            if o.n == 0: raise ZeroDivisionError('division by 0 modulo p')
            return F(s.n * pow(o.n, -1, p))
        def __rtruediv__(s, o): return F.of(o) / s
        def has0(s): return s.n == 0
        def size(s): return int(s.n != 0)
        def low(s): return int(s.n != 0)
    F.p = p; return F
