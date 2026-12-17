"""Small field classes for exact_halves.py: F_p (flint.nmod), rational functions F_p(x) (RF), number fields Q[x]/(m) (NF)."""
from fractions import Fraction as Fr
import flint
def nmod_conv(p):
    def conv(x):
        if isinstance(x, (int, Fr)):
            x = Fr(x); return flint.nmod(x.numerator, p)/flint.nmod(x.denominator, p)
        return x
    return conv
class RF:
    """element num/den of F_p(x), num, den: flint.nmod_poly, den monic, gcd 1"""
    __slots__ = ('n', 'd')
    p = None
    def __init__(s, n, d=None, red=True):
        if d is None: d = flint.nmod_poly([1], RF.p)
        if red:
            g = n.gcd(d)
            if g.degree() > 0: n, d = n//g, d//g
            lc = d.coeffs()[-1]
            if lc != 1: n, d = n*(1/lc), d*(1/lc)
        s.n, s.d = n, d
    @staticmethod
    def const(x):
        x = Fr(x); return RF(flint.nmod_poly([flint.nmod(x.numerator, RF.p)/flint.nmod(x.denominator, RF.p)], RF.p), red=False)
    @staticmethod
    def gen(): return RF(flint.nmod_poly([0, 1], RF.p), red=False)
    def _c(s, o): return o if isinstance(o, RF) else RF.const(o)
    def __add__(s, o): o = s._c(o); return RF(s.n*o.d+o.n*s.d, s.d*o.d) if s.d != o.d else RF(s.n+o.n, s.d)
    __radd__ = __add__
    def __neg__(s): return RF(-s.n, s.d, red=False)
    def __sub__(s, o): return s+(-s._c(o))
    def __rsub__(s, o): return s._c(o)-s
    def __mul__(s, o): o = s._c(o); return RF(s.n*o.n, s.d*o.d)
    __rmul__ = __mul__
    def __truediv__(s, o):
        o = s._c(o)
        if o.n.is_zero(): raise ZeroDivisionError
        return RF(s.n*o.d, s.d*o.n)
    def __rtruediv__(s, o): return s._c(o)/s
    def __eq__(s, o):
        o = s._c(o); return (s.n*o.d-o.n*s.d).is_zero()
    def __ne__(s, o): return not s == o
    def __hash__(s): return 0
def rf_conv(x): return x if isinstance(x, RF) else RF.const(x)
class NF:
    """element of Q[x]/(m), m irreducible (flint.fmpq_poly)"""
    __slots__ = ('v',)
    m = None
    def __init__(s, v): s.v = v % NF.m if v.degree() >= NF.m.degree() else v
    @staticmethod
    def const(x): x = Fr(x); return NF(flint.fmpq_poly([flint.fmpq(x.numerator, x.denominator)]))
    @staticmethod
    def gen(): return NF(flint.fmpq_poly([0, 1]))
    def _c(s, o): return o if isinstance(o, NF) else NF.const(o)
    def __add__(s, o): return NF(s.v+s._c(o).v)
    __radd__ = __add__
    def __neg__(s): return NF(-s.v)
    def __sub__(s, o): return NF(s.v-s._c(o).v)
    def __rsub__(s, o): return NF(s._c(o).v-s.v)
    def __mul__(s, o): return NF(s.v*s._c(o).v)
    __rmul__ = __mul__
    def inv(s):
        if s.v.is_zero(): raise ZeroDivisionError
        g, u, w = s.v.xgcd(NF.m); assert g.degree() == 0
        return NF(u/g.coeffs()[0])
    def __truediv__(s, o): return s*s._c(o).inv()
    def __rtruediv__(s, o): return s._c(o)*s.inv()
    def __pow__(s, k):
        r = NF.const(1); b = s
        while k:
            if k & 1: r = r*b
            b = b*b; k >>= 1
        return r
    def __eq__(s, o): return (s.v-s._c(o).v).is_zero()
    def __ne__(s, o): return not s == o
    def __hash__(s): return 0
def nf_conv(x): return x if isinstance(x, NF) else NF.const(x)
class FQ:
    """element of F_p[T]/(m), m irreducible (flint.nmod_poly): a finite field"""
    __slots__ = ('v',)
    m = None
    def __init__(s, v): s.v = v % FQ.m
    @staticmethod
    def const(x):
        x = Fr(x); p = FQ.m.modulus(); return FQ(flint.nmod_poly([flint.nmod(x.numerator, p)/flint.nmod(x.denominator, p)], p))
    @staticmethod
    def from_poly(v): return FQ(v)
    def _c(s, o): return o if isinstance(o, FQ) else FQ.const(o)
    def __add__(s, o): return FQ(s.v+s._c(o).v)
    __radd__ = __add__
    def __neg__(s): return FQ(-s.v)
    def __sub__(s, o): return FQ(s.v-s._c(o).v)
    def __rsub__(s, o): return FQ(s._c(o).v-s.v)
    def __mul__(s, o): return FQ(s.v*s._c(o).v)
    __rmul__ = __mul__
    def inv(s):
        if s.v.is_zero(): raise ZeroDivisionError('FQ: inverse of 0')
        g, u, w = s.v.xgcd(FQ.m); assert g.degree() == 0
        return FQ(u*(1/g.coeffs()[0]))
    def __truediv__(s, o): return s*s._c(o).inv()
    def __rtruediv__(s, o): return s._c(o)*s.inv()
    def __pow__(s, k):
        r = FQ.const(1)
        for _ in range(k): r = r*s
        return r
    def __eq__(s, o): return (s.v-s._c(o).v).is_zero()
    def __ne__(s, o): return not s == o
    def __hash__(s): return 0
def fq_conv(x): return x if isinstance(x, FQ) else FQ.const(x)
class T2:
    """element u0 + u1 w of K(w), w^2 = T2.delta, K = the field of the base elements (NF); a field if delta is not a
    square in K"""
    __slots__ = ('u0', 'u1')
    delta = None
    base = None          # conversion into K
    def __init__(s, u0, u1=None):
        s.u0 = u0; s.u1 = u1 if u1 is not None else T2.base(0)
    @staticmethod
    def const(x): return T2(T2.base(Fr(x)))
    def _c(s, o): return o if isinstance(o, T2) else (T2(o) if not isinstance(o, (int, Fr)) else T2.const(o))
    def __add__(s, o): o = s._c(o); return T2(s.u0+o.u0, s.u1+o.u1)
    __radd__ = __add__
    def __neg__(s): return T2(-s.u0, -s.u1)
    def __sub__(s, o): o = s._c(o); return T2(s.u0-o.u0, s.u1-o.u1)
    def __rsub__(s, o): return s._c(o)-s
    def __mul__(s, o):
        o = s._c(o); return T2(s.u0*o.u0+s.u1*o.u1*T2.delta, s.u0*o.u1+s.u1*o.u0)
    __rmul__ = __mul__
    def inv(s):
        n = s.u0*s.u0-s.u1*s.u1*T2.delta
        if n == 0: raise ZeroDivisionError('T2: inverse of 0')
        ni = 1/n
        return T2(s.u0*ni, -s.u1*ni)
    def __truediv__(s, o): return s*s._c(o).inv()
    def __rtruediv__(s, o): return s._c(o)*s.inv()
    def __pow__(s, k):
        r = T2.const(1); b = s
        while k:
            if k & 1: r = r*b
            b = b*b; k >>= 1
        return r
    def __eq__(s, o): o = s._c(o); return s.u0 == o.u0 and s.u1 == o.u1
    def __ne__(s, o): return not s == o
    def __hash__(s): return 0
def t2_conv(x): return x if isinstance(x, T2) else T2.const(x)
def quad_ext(base_conv, delta, name='Q2'):
    """a new class for K(w), w^2 = delta (delta in K, given as an element of the base class); base_conv converts
    ints/Fractions into K.  Elements u0 + u1 w."""
    class QE:
        __slots__ = ('u0', 'u1')
        def __init__(s, u0, u1=None): s.u0 = u0; s.u1 = u1 if u1 is not None else base_conv(0)
        @staticmethod
        def const(x): return QE(base_conv(Fr(x)))
        def _c(s, o):
            if isinstance(o, QE): return o
            if isinstance(o, (int, Fr)): return QE.const(o)
            return QE(o)
        def __add__(s, o): o = s._c(o); return QE(s.u0+o.u0, s.u1+o.u1)
        __radd__ = __add__
        def __neg__(s): return QE(-s.u0, -s.u1)
        def __sub__(s, o): o = s._c(o); return QE(s.u0-o.u0, s.u1-o.u1)
        def __rsub__(s, o): return s._c(o)-s
        def __mul__(s, o): o = s._c(o); return QE(s.u0*o.u0+s.u1*o.u1*QE.delta, s.u0*o.u1+s.u1*o.u0)
        __rmul__ = __mul__
        def inv(s):
            n = s.u0*s.u0-s.u1*s.u1*QE.delta
            if n == 0: raise ZeroDivisionError(name+': inverse of 0')
            ni = 1/n; return QE(s.u0*ni, -s.u1*ni)
        def __truediv__(s, o): return s*s._c(o).inv()
        def __rtruediv__(s, o): return s._c(o)*s.inv()
        def __pow__(s, k):
            r = QE.const(1); b = s
            while k:
                if k & 1: r = r*b
                b = b*b; k >>= 1
            return r
        def __eq__(s, o): o = s._c(o); return s.u0 == o.u0 and s.u1 == o.u1
        def __ne__(s, o): return not s == o
        def __hash__(s): return 0
    QE.delta = delta; QE.__name__ = name
    def conv(x): return x if isinstance(x, QE) else (QE.const(x) if isinstance(x, (int, Fr)) else QE(x))
    return QE, conv
