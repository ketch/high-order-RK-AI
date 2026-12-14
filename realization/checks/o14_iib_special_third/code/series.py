"""Exact number fields and truncated Laurent series with precision tracking (own pure-Python code).

NF: K = Q[x]/(m(x)), m monic with integer coefficients.  Elements: (tuple of ints, positive int den).
LS: Laurent series sum_{i>=val} c_i v^i known exactly for exponents < prec (absolute precision).
Every coefficient that an LS reports is exact; unknown coefficients are never guessed.
"""
from fractions import Fraction
from math import gcd
import sympy as sp


class NF:
    def __init__(self, m):
        """m: list of integers, ascending, monic (m[-1] == 1)."""
        assert m[-1] == 1
        self.m = [int(c) for c in m]
        self.n = len(m) - 1
        self.zero = NFE(self, (0,) * self.n, 1)
        self.one = NFE(self, (1,) + (0,) * (self.n - 1), 1)

    def __call__(self, v):
        if isinstance(v, NFE):
            return v
        if isinstance(v, (int, Fraction)):
            v = Fraction(v)
            return NFE(self, (v.numerator,) + (0,) * (self.n - 1), v.denominator)
        # list of Fractions/ints = coefficients in x
        fr = [Fraction(c) for c in v]
        den = 1
        for c in fr:
            den = den * c.denominator // gcd(den, c.denominator)
        nums = [int(c * den) for c in fr]
        return NFE(self, tuple(self._reduce(nums)), den).norm()

    def _reduce(self, nums):
        n, m = self.n, self.m
        nums = list(nums) + [0] * max(0, n - len(nums))
        for i in range(len(nums) - 1, n - 1, -1):
            c = nums[i]
            if c:
                for j in range(n):
                    nums[i - n + j] -= c * m[j]
                nums[i] = 0
        return nums[:n]

    def gen(self):
        return self([0, 1]) if self.n > 1 else self(-self.m[0])


class NFE:
    __slots__ = ('K', 'c', 'd')

    def __init__(self, K, c, d):
        self.K, self.c, self.d = K, c, d

    def norm(self):
        g = self.d
        for x in self.c:
            if g == 1:
                break
            g = gcd(g, x)
        if g > 1:
            return NFE(self.K, tuple(x // g for x in self.c), self.d // g)
        return self

    def iszero(self):
        return not any(self.c)

    def __bool__(self):
        return not self.iszero()

    def _co(self, o):
        return o if isinstance(o, NFE) else self.K(o)

    def __add__(self, o):
        o = self._co(o)
        if self.d == o.d:
            return NFE(self.K, tuple(a + b for a, b in zip(self.c, o.c)), self.d).norm()
        return NFE(self.K, tuple(a * o.d + b * self.d for a, b in zip(self.c, o.c)), self.d * o.d).norm()
    __radd__ = __add__

    def __neg__(self):
        return NFE(self.K, tuple(-a for a in self.c), self.d)

    def __sub__(self, o):
        return self + (-self._co(o))

    def __rsub__(self, o):
        return self._co(o) - self

    def __mul__(self, o):
        if isinstance(o, int):
            return NFE(self.K, tuple(a * o for a in self.c), self.d).norm()
        if isinstance(o, Fraction):
            return NFE(self.K, tuple(a * o.numerator for a in self.c), self.d * o.denominator).norm()
        n = self.K.n
        a, b = self.c, o.c
        prod = [0] * (2 * n - 1)
        for i, x in enumerate(a):
            if x:
                for j, yv in enumerate(b):
                    if yv:
                        prod[i + j] += x * yv
        return NFE(self.K, tuple(self.K._reduce(prod)), self.d * o.d).norm()
    __rmul__ = __mul__

    def inv(self):
        x = sp.Symbol('x')
        n = self.K.n
        a = sp.Poly(list(reversed([sp.Rational(c, self.d) for c in self.c])), x, domain='QQ')
        m = sp.Poly(list(reversed(self.K.m)), x, domain='QQ')
        s, t, g = sp.gcdex(a, m)
        assert g.degree() == 0, 'not invertible'
        s = s * (1 / g.as_expr())
        coeffs = list(reversed(sp.Poly(s, x).all_coeffs()))
        return self.K([Fraction(int(sp.Rational(c).p), int(sp.Rational(c).q)) for c in coeffs])

    def __truediv__(self, o):
        if isinstance(o, (int, Fraction)):
            return self * (Fraction(1) / Fraction(o))
        return self * o.inv()

    def __eq__(self, o):
        return (self - o).iszero()

    def to_fractions(self):
        return [Fraction(c, self.d) for c in self.c]

    def modp(self, p, root):
        """image under x -> root in F_p (root: a residue with m(root) = 0 mod p)."""
        s = 0
        for c in reversed(self.c):
            s = (s * root + c) % p
        return s * pow(self.d % p, p - 2, p) % p


class LS:
    """Truncated Laurent series over a field K (elements support +,-,*,inv, bool)."""
    __slots__ = ('K', 'val', 'co', 'prec')

    def __init__(self, K, val, co, prec):
        self.K = K
        co = list(co)[:max(0, prec - val)]
        # strip exact zeros at the front
        i = 0
        while i < len(co) and not co[i]:
            i += 1
        self.co = co[i:]
        self.val = val + i if self.co else prec
        self.prec = prec

    @staticmethod
    def const(K, a, prec):
        return LS(K, 0, [a], prec)

    @staticmethod
    def var(K, prec):  # the parameter v
        return LS(K, 1, [K.one], prec)

    def _co(self, o):
        if isinstance(o, LS):
            return o
        return LS(self.K, 0, [self.K(o) if not isinstance(o, NFE) else o], 10**9)

    def coeff(self, i):
        if i >= self.prec:
            raise ValueError('coefficient beyond precision')
        if i < self.val:
            return self.K.zero
        j = i - self.val
        return self.co[j] if j < len(self.co) else self.K.zero

    def __add__(self, o):
        o = self._co(o)
        prec = min(self.prec, o.prec)
        v = min(self.val, o.val, prec)
        ends = [x.val + len(x.co) for x in (self, o) if x.co]
        top = min(prec, max(ends)) if ends else v
        co = []
        for i in range(v, top):
            co.append(self.coeff(i) + o.coeff(i))
        return LS(self.K, v, co, prec)
    __radd__ = __add__

    def __neg__(self):
        return LS(self.K, self.val, [-a for a in self.co], self.prec)

    def __sub__(self, o):
        return self + (-self._co(o))

    def __rsub__(self, o):
        return self._co(o) - self

    def __mul__(self, o):
        if isinstance(o, (int, Fraction, NFE)):
            if isinstance(o, NFE):
                return LS(self.K, self.val, [a * o for a in self.co], self.prec)
            if o == 0:
                return LS(self.K, self.prec, [], self.prec)
            return LS(self.K, self.val, [a * o for a in self.co], self.prec)
        o = self._co(o)
        if not self.co and not o.co:
            v = self.val + o.val
            return LS(self.K, v, [], v)
        prec = min(self.val + o.prec, o.val + self.prec)
        v = self.val + o.val
        n = min(prec - v, len(self.co) + len(o.co) - 1)
        co = [self.K.zero] * max(n, 0)
        for i, a in enumerate(self.co[:n]):
            if a:
                for j, b in enumerate(o.co[:n - i]):
                    if b:
                        co[i + j] = co[i + j] + a * b
        return LS(self.K, v, co, prec)
    __rmul__ = __mul__

    def inv(self):
        if not self.co:
            raise ZeroDivisionError('series zero to known precision')
        rel = self.prec - self.val
        a0inv = self.co[0].inv()
        if len(self.co) == 1:          # a monomial: its inverse is a monomial (exact)
            return LS(self.K, -self.val, [a0inv], -self.val + rel)
        out = [a0inv]
        for i in range(1, rel):
            s = self.K.zero
            for j in range(1, min(i, len(self.co) - 1) + 1):
                s = s + self.co[j] * out[i - j]
            out.append(-(s * a0inv))
        return LS(self.K, -self.val, out, -self.val + rel)

    def __truediv__(self, o):
        if isinstance(o, (int, Fraction)):
            return self * (Fraction(1) / Fraction(o))
        return self * self._co(o).inv()

    def __rtruediv__(self, o):
        return self._co(o) * self.inv()

    def __pow__(self, e):
        r = None
        for _ in range(e):
            r = self if r is None else r * self
        return r if r is not None else LS.const(self.K, self.K.one, self.prec)

    def shift(self, s):
        return LS(self.K, self.val + s, self.co, self.prec + s)

    def order(self):
        """(valuation, exact?) ; exact False means all known coefficients vanish."""
        return (self.val, bool(self.co))

    def __repr__(self):
        return 'LS(val=%d, prec=%d, n=%d)' % (self.val, self.prec, len(self.co))
