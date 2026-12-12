# Checker B: two coefficient rings with one interface.
#   PF(p):   the prime field F_p.
#   AF(p,F): the algebra F_p[D]/(F) for squarefree F mod p (a product of the residue fields of all Galois orbits
#            of F at p).  An element is nonzero in every residue field iff it is a unit; inv() fails fast on a
#            non-unit.  Multiplication: numpy convolution (int64 is exact for n p^2 < 2^63) and a precomputed
#            reduction matrix.
from fractions import Fraction
import numpy as np

class NonUnit(Exception):
    pass

class PF:
    def __init__(self, p):
        self.p = p
    def c(self, x):
        if isinstance(x, Fraction):
            return FE(self, x.numerator) * FE(self, x.denominator).inv()
        return FE(self, int(x))
    @property
    def zero(self): return FE(self, 0)
    @property
    def one(self): return FE(self, 1)

class FE:
    __slots__ = ("R", "v")
    def __init__(self, R, v):
        self.R = R; self.v = v % R.p
    def _c(self, o):
        return o if isinstance(o, FE) else self.R.c(o)
    def __add__(self, o): o = self._c(o); return FE(self.R, self.v + o.v)
    __radd__ = __add__
    def __sub__(self, o): o = self._c(o); return FE(self.R, self.v - o.v)
    def __rsub__(self, o): o = self._c(o); return FE(self.R, o.v - self.v)
    def __mul__(self, o): o = self._c(o); return FE(self.R, self.v * o.v)
    __rmul__ = __mul__
    def __neg__(self): return FE(self.R, -self.v)
    def __truediv__(self, o): return self * self._c(o).inv()
    def inv(self):
        if self.v == 0:
            raise NonUnit("zero in F_p")
        return FE(self.R, pow(self.v, self.R.p - 2, self.R.p))
    def iszero(self): return self.v == 0
    def isunit(self): return self.v != 0
    def __pow__(self, e): return FE(self.R, pow(self.v, e, self.R.p))
    def rep(self): return str(self.v)
    def gcddeg(self): return 0 if self.v else 1

def poly_gcd_np(a, b, p):
    """monic gcd of two coefficient arrays (ascending) over F_p, plain Euclid"""
    a = trim(np.array(a, dtype=np.int64) % p); b = trim(np.array(b, dtype=np.int64) % p)
    while len(b):
        a, b = b, poly_rem_np(a, b, p)
    if len(a) == 0:
        return a
    return a * pow(int(a[-1]), p - 2, p) % p

def trim(a):
    nz = np.nonzero(a)[0]
    return a[: nz[-1] + 1] if len(nz) else a[:0]

def poly_rem_np(a, b, p):
    a = a.copy()
    db = len(b) - 1
    ib = pow(int(b[-1]), p - 2, p)
    while len(a) - 1 >= db and len(a):
        q = int(a[-1]) * ib % p
        sh = len(a) - 1 - db
        a[sh:] = (a[sh:] - q * b) % p
        a = trim(a)
    return a

class AF:
    def __init__(self, p, Fint):
        """Fint: integer coefficients of F, ascending"""
        self.p = p
        F = np.array([x % p for x in Fint], dtype=np.int64)
        assert F[-1] != 0, "leading coefficient of F vanishes mod p"
        self.n = n = len(F) - 1
        assert n * p * p < 2**62
        self.F = F * pow(int(F[-1]), p - 2, p) % p  # monic
        # reduction matrix: rows = t^(n+i) mod F, i = 0..n-2
        Red = np.zeros((n - 1, n), dtype=np.int64)
        cur = (-self.F[:n]) % p  # t^n mod F
        for i in range(n - 1):
            Red[i] = cur
            # multiply by t
            top = cur[-1]
            nxt = np.empty(n, dtype=np.int64)
            nxt[0] = 0
            nxt[1:] = cur[:-1]
            cur = (nxt - top * self.F[:n]) % p
        self.Red = Red
    def c(self, x):
        if isinstance(x, Fraction):
            v = x.numerator % self.p * pow(x.denominator % self.p, self.p - 2, self.p) % self.p
        else:
            v = int(x) % self.p
        a = np.zeros(self.n, dtype=np.int64); a[0] = v
        return AE(self, a)
    @property
    def zero(self): return self.c(0)
    @property
    def one(self): return self.c(1)
    def gen(self):
        a = np.zeros(self.n, dtype=np.int64); a[1] = 1
        return AE(self, a)
    def from_poly(self, coeffs):
        """integer polynomial in D (ascending) -> element"""
        acc = np.zeros(2 * self.n - 1 if len(coeffs) > self.n else self.n, dtype=np.int64)
        arr = np.array([x % self.p for x in coeffs], dtype=np.int64)
        return AE(self, self.reduce(arr))
    def reduce(self, prod):
        p, n = self.p, self.n
        prod = prod % p
        if len(prod) <= n:
            out = np.zeros(n, dtype=np.int64); out[: len(prod)] = prod
            return out
        assert len(prod) <= 2 * n - 1
        hi = prod[n:]
        out = (prod[:n] + hi @ self.Red[: len(hi)]) % p
        return out

class AE:
    __slots__ = ("R", "v")
    def __init__(self, R, v):
        self.R = R; self.v = v
    def _c(self, o):
        return o if isinstance(o, AE) else self.R.c(o)
    def __add__(self, o): o = self._c(o); return AE(self.R, (self.v + o.v) % self.R.p)
    __radd__ = __add__
    def __sub__(self, o): o = self._c(o); return AE(self.R, (self.v - o.v) % self.R.p)
    def __rsub__(self, o): o = self._c(o); return AE(self.R, (o.v - self.v) % self.R.p)
    def __neg__(self): return AE(self.R, (-self.v) % self.R.p)
    def __mul__(self, o):
        if isinstance(o, (int, Fraction)) or (isinstance(o, AE) and not o.v[1:].any()):
            s = int(o.v[0]) if isinstance(o, AE) else int(self.R.c(o).v[0])
            return AE(self.R, self.v * s % self.R.p)
        if not self.v[1:].any():
            return AE(self.R, o.v * int(self.v[0]) % self.R.p)
        return AE(self.R, self.R.reduce(np.convolve(self.v, o.v)))
    __rmul__ = __mul__
    def __truediv__(self, o): return self * self._c(o).inv()
    def __pow__(self, e):
        r = self.R.one; b = self
        while e:
            if e & 1: r = r * b
            b = b * b; e >>= 1
        return r
    def iszero(self): return not self.v.any()
    def gcddeg(self):
        """degree of gcd(element, F): 0 iff unit; n iff zero"""
        if self.iszero():
            return self.R.n
        g = poly_gcd_np(self.v, self.R.F, self.R.p)
        return len(g) - 1
    def isunit(self): return self.gcddeg() == 0
    def inv(self):
        p, n = self.R.p, self.R.n
        # extended Euclid: find s with s*a = 1 mod F
        r0 = self.R.F.copy(); s0 = np.zeros(1, dtype=np.int64)
        r1 = trim(self.v.copy()); s1 = np.ones(1, dtype=np.int64)
        if len(r1) == 0:
            raise NonUnit("zero element")
        while len(r1) > 1:
            # r0 = q r1 + r, s accordingly, one leading term at a time
            ib = pow(int(r1[-1]), p - 2, p)
            d1 = len(r1) - 1
            while len(r0) - 1 >= d1 and len(r0):
                q = int(r0[-1]) * ib % p
                sh = len(r0) - 1 - d1
                r0[sh:] = (r0[sh:] - q * r1) % p
                r0 = trim(r0)
                need = sh + len(s1)
                if len(s0) < need:
                    s0 = np.concatenate([s0, np.zeros(need - len(s0), dtype=np.int64)])
                s0[sh:sh + len(s1)] = (s0[sh:sh + len(s1)] - q * s1) % p
            if len(r0) == 0:
                raise NonUnit("non-unit: gcd degree %d" % (len(r1) - 1))
            r0, r1 = r1, r0
            s0, s1 = s1, s0
        c0 = pow(int(r1[0]), p - 2, p)
        s = trim(s1 % p) * c0 % p
        if len(s) > n:
            s = poly_rem_np(s, self.R.F, p)
        out = np.zeros(n, dtype=np.int64); out[: len(s)] = s
        res = AE(self.R, out)
        chk = res * self
        assert chk.v[0] == 1 and not chk.v[1:].any()
        return res
    def rep(self):
        return "unit" if self.isunit() else "gcd-degree %d" % self.gcddeg()
