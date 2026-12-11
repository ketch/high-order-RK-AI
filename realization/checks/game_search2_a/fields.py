"""Exact field arithmetic for checker A of game_search2 (own code, not the author's nf.py / qe.py).

NF(m): Q[x]/(m) for an irreducible m in Q[x], elements are fmpq_poly reduced modulo m.
QX(base, D): base(s) with s^2 = D (D in base, not a square), elements are pairs (u, v) = u + v s.
Both have: add, sub, mul, neg, inv, iszero, and a homomorphism to F_p (redp) given a root of m mod p
(and a square root of D mod p).
"""
import re
from flint import fmpq, fmpq_poly, fmpz


class NF:
    """The field Q[x]/(m)."""
    def __init__(self, m):
        assert isinstance(m, fmpq_poly) and m.degree() >= 1
        self.m = m
        self.deg = m.degree()

    def el(self, p):
        if not isinstance(p, fmpq_poly):
            p = fmpq_poly([p])
        return E(self, p % self.m)

    def zero(self):
        return E(self, fmpq_poly([]))

    def one(self):
        return E(self, fmpq_poly([1]))


class E:
    __slots__ = ("F", "p")

    def __init__(self, F, p):
        self.F = F; self.p = p

    def _c(self, b):
        if isinstance(b, E):
            assert b.F is self.F
            return b.p
        assert isinstance(b, (int, fmpq, fmpz)), type(b)
        return fmpq_poly([b])

    def __add__(self, b):
        if isinstance(b, Q2): return NotImplemented
        return E(self.F, self.p + self._c(b))
    __radd__ = __add__
    def __sub__(self, b):
        if isinstance(b, Q2): return NotImplemented
        return E(self.F, self.p - self._c(b))
    def __rsub__(self, b): return E(self.F, self._c(b) - self.p)
    def __mul__(self, b):
        if isinstance(b, Q2): return NotImplemented
        return E(self.F, (self.p * self._c(b)) % self.F.m)
    __rmul__ = __mul__
    def __neg__(self): return E(self.F, -self.p)

    def iszero(self): return self.p.is_zero()

    def inv(self):
        assert not self.p.is_zero(), "inverse of 0"
        g, s, t = self.p.xgcd(self.F.m)
        assert g == 1, "not invertible: modulus not irreducible?"
        r = E(self.F, s % self.F.m)
        assert (r * self - 1).iszero()
        return r


class QX:
    """base(s), s^2 = D."""
    def __init__(self, base, D):
        self.base = base; self.D = D

    def el(self, u, v=None):
        if not isinstance(u, (E, Q2)):
            u = self.base.el(u) if hasattr(self.base, 'el') else u
        if v is None:
            v = self.base.zero()
        return Q2(self, u, v)

    def zero(self): return Q2(self, self.base.zero(), self.base.zero())
    def one(self): return Q2(self, self.base.one(), self.base.zero())


class Q2:
    __slots__ = ("F", "u", "v")

    def __init__(self, F, u, v):
        self.F = F; self.u = u; self.v = v

    def _c(self, b):
        if isinstance(b, Q2):
            assert b.F is self.F
            return b
        if isinstance(b, E):
            return Q2(self.F, b, self.F.base.zero())
        return Q2(self.F, self.F.base.el(b), self.F.base.zero())

    def __add__(self, b): b = self._c(b); return Q2(self.F, self.u + b.u, self.v + b.v)
    __radd__ = __add__
    def __sub__(self, b): b = self._c(b); return Q2(self.F, self.u - b.u, self.v - b.v)
    def __rsub__(self, b): b = self._c(b); return Q2(self.F, b.u - self.u, b.v - self.v)
    def __mul__(self, b):
        b = self._c(b)
        return Q2(self.F, self.u * b.u + self.v * b.v * self.F.D, self.u * b.v + self.v * b.u)
    __rmul__ = __mul__
    def __neg__(self): return Q2(self.F, -self.u, -self.v)
    def iszero(self): return self.u.iszero() and self.v.iszero()

    def inv(self):
        n = self.u * self.u - self.v * self.v * self.F.D
        assert not n.iszero(), "zero norm: D a square or element 0"
        ni = n.inv()
        r = Q2(self.F, self.u * ni, -(self.v * ni))
        assert (r * self - 1).iszero()
        return r


# ---------- reduction modulo p (ring homomorphisms) ----------

def rat_mod(q, p):
    q = fmpq(q)
    num, den = int(q.p), int(q.q)
    assert den % p != 0, "denominator divisible by p"
    return num * pow(den, -1, p) % p


def poly_at(poly, r, p):
    """value of an fmpq_poly at r modulo p (requires p-integral coefficients)."""
    acc = 0
    for c in reversed(poly.coeffs()):
        acc = (acc * r + rat_mod(c, p)) % p
    return acc


def red(x, p, roots):
    """roots: list of the images of the generators, innermost first."""
    if isinstance(x, E):
        return poly_at(x.p, roots[0], p)
    if isinstance(x, Q2):
        return (red(x.u, p, roots[:-1]) + red(x.v, p, roots[:-1]) * roots[-1]) % p
    return rat_mod(x, p)


# ---------- parsing of fmpq_poly strings (flint's str format) ----------

_term = re.compile(r'^(?:\((?P<c1>-?\d+(?:/\d+)?)\)|(?P<c2>-?\d+(?:/\d+)?))?(?:\*?(?P<x>x)(?:\^(?P<e>\d+))?)?$')


def parse_poly(s):
    s = s.strip()
    if s == "0":
        return fmpq_poly([])
    coeffs = {}
    for t in s.split(" + "):
        mt = _term.match(t)
        assert mt and t, f"cannot parse term {t[:80]}"
        c = mt.group('c1') or mt.group('c2')
        c = fmpq(1) if c is None else (fmpq(*map(int, c.split('/'))) if '/' in c else fmpq(int(c)))
        e = 0 if mt.group('x') is None else (int(mt.group('e')) if mt.group('e') else 1)
        assert e not in coeffs
        coeffs[e] = c
    p = fmpq_poly([coeffs.get(i, 0) for i in range(max(coeffs) + 1)])
    assert str(p) == s, "round trip of the parsed polynomial failed"
    return p
