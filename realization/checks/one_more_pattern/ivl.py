"""Interval arithmetic on fixed-point integers (own code, no library).  An interval is [lo, hi]*2^-P with integers lo <= hi.
Sums are exact; products and quotients are rounded outward with integer floor division.  D = value and gradient (forward differentiation)."""
P = 900
ONE = 1 << P
def fl(a): return a >> P                      # floor
def ce(a): return -((-a) >> P)                # ceiling
class I:
    __slots__ = ('lo', 'hi')
    def __init__(s, lo, hi=None):
        s.lo, s.hi = lo, (lo if hi is None else hi); assert s.lo <= s.hi
    @staticmethod
    def of(x): return x if isinstance(x, I) else Q(x, 1)
    def __add__(s, o):
        if isinstance(o, D): return NotImplemented
        o = I.of(o); return I(s.lo+o.lo, s.hi+o.hi)
    __radd__ = __add__
    def __neg__(s): return I(-s.hi, -s.lo)
    def __sub__(s, o):
        if isinstance(o, D): return NotImplemented
        o = I.of(o); return I(s.lo-o.hi, s.hi-o.lo)
    def __rsub__(s, o): return I.of(o)-s
    def __mul__(s, o):
        if isinstance(o, D): return NotImplemented
        if isinstance(o, int): return I(s.lo*o, s.hi*o) if o >= 0 else I(s.hi*o, s.lo*o)
        q = (s.lo*o.lo, s.lo*o.hi, s.hi*o.lo, s.hi*o.hi); return I(fl(min(q)), ce(max(q)))
    __rmul__ = __mul__
    def __truediv__(s, o):
        if isinstance(o, D): return NotImplemented
        o = I.of(o)
        if o.lo <= 0 <= o.hi: raise ZeroDivisionError('divisor interval contains 0')
        n = [(a << P, b) for a in (s.lo, s.hi) for b in (o.lo, o.hi)]
        return I(min(a//b for a, b in n), max(-((-a)//b) for a, b in n))
    def __rtruediv__(s, o): return I.of(o)/s
    def has0(s): return s.lo <= 0 <= s.hi
    def mid(s): return I((s.lo+s.hi)//2)
    def inside(s, o): return o.lo < s.lo and s.hi < o.hi      # interior
    def mag(s): return max(abs(s.lo), abs(s.hi))
def Q(a, b=1):
    """enclosure of the rational number a/b"""
    if b < 0: a, b = -a, -b
    return I((a << P)//b, -((-a << P)//b))
def flt(x):
    """a double near the midpoint, for printing and pivot choice only"""
    m = x.lo+x.hi; s = -1 if m < 0 else 1; m = abs(m); k = max(0, m.bit_length()-60); return s*float(m >> k)*2.0**(k-P-1)
def rad(x):
    m = x.hi-x.lo; k = max(0, m.bit_length()-60); e = k-P-1; return float(m >> k)*2.0**e if e > -1070 else 0.0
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
def val(x): return x.v if isinstance(x, D) else x
