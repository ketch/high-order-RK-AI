"""Exact arithmetic in Q(d) and Q(d)[z]/(z^2+l*z+k), using python-flint."""
from fractions import Fraction
from flint import fmpq, fmpq_poly


class Base:
    modulus = None

    def __init__(self, value):
        self.v = value % self.modulus if value.degree() >= self.modulus.degree() else value

    @classmethod
    def coerce(cls, value):
        if isinstance(value, cls):
            return value
        q = Fraction(value)
        return cls(fmpq_poly([fmpq(q.numerator,q.denominator)]))

    def __add__(self, other): return Base(self.v+self.coerce(other).v)
    __radd__ = __add__
    def __sub__(self, other): return Base(self.v-self.coerce(other).v)
    def __rsub__(self, other): return self.coerce(other)-self
    def __neg__(self): return Base(-self.v)
    def __mul__(self, other): return Base(self.v*self.coerce(other).v)
    __rmul__ = __mul__
    def __eq__(self, other): return self.v == self.coerce(other).v
    def inverse(self):
        if not self.v: raise ZeroDivisionError
        g,u,_ = self.v.xgcd(self.modulus)
        assert g.degree()==0
        return Base(u/g[0])
    def __truediv__(self, other): return self*self.coerce(other).inverse()
    def __rtruediv__(self, other): return self.inverse()*other


class Extension:
    l = k = None

    def __init__(self, a, b=0):
        self.a, self.b = Base.coerce(a), Base.coerce(b)

    @classmethod
    def coerce(cls, x):
        return x if isinstance(x, cls) else cls(x)

    def __add__(self, other):
        other=self.coerce(other)
        return Extension(self.a+other.a,self.b+other.b)
    __radd__ = __add__
    def __neg__(self): return Extension(-self.a,-self.b)
    def __sub__(self, other): return self+(-self.coerce(other))
    def __rsub__(self, other): return self.coerce(other)+(-self)
    def __mul__(self, other):
        other=self.coerce(other)
        if self.b == 0: return Extension(self.a*other.a,self.a*other.b)
        if other.b == 0: return Extension(self.a*other.a,self.b*other.a)
        bb=self.b*other.b
        return Extension(self.a*other.a-self.k*bb,self.b*other.a+self.a*other.b-self.l*bb)
    __rmul__ = __mul__
    def inverse(self):
        if self.b == 0: return Extension(self.a.inverse())
        c=self.a-self.l*self.b
        inv_norm=(self.a*c+self.k*self.b*self.b).inverse()
        return Extension(c*inv_norm,-self.b*inv_norm)
    def __truediv__(self, other): return self*self.coerce(other).inverse()
    def __rtruediv__(self, other): return self.inverse()*other
    def __eq__(self, other):
        other=self.coerce(other)
        return self.a==other.a and self.b==other.b


def setup(circuit):
    P = fmpq_poly(list(reversed(circuit.p)))
    Base.modulus = P/P.leading_coefficient()
    d = Base(fmpq_poly([0,1]))
    Extension.l,Extension.k = circuit.evaluator(['l','k'],Base.coerce)({'d':d})
    return d, Extension(0,1)
