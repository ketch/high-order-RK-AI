"""Exact arithmetic in the field K of the 7-point Lobatto nodes (certifier, 2026-12-04).

On [-1, 1] the interior Lobatto nodes are 0, +-s, +-t with s^2 = r+, t^2 = r-, r+- = (15 +- 2 sqrt 15)/33,
s = 0.8302238962785670, t = 0.4688487934707142. K = Q(s, t) has degree 8 over Q (sympy: s + 2t has a
minimal polynomial of degree 8). Representation: tower Q(s) = Q[s]/(33 s^4 - 30 s^2 + 5), then
K = Q(s)[t]/(t^2 - r-), with r- = (30 - 33 s^2)/33 (because sqrt 15 = (33 s^2 - 15)/2 in Q(s)).
An element is a + b t with a, b in Q(s) (python-flint fmpq_poly reduced mod ms). The real embedding used
throughout is s > 0, t > 0. Nodes on [0, 1]: th = (1, (1-s)/2, (1-t)/2, 1/2, (1+t)/2, (1+s)/2, 1) with
th[0] = 0; weights w = 1 / (42 P_6(x)^2), x = 2 th - 1.
"""
from flint import fmpq, fmpq_poly, arb, ctx

MS = fmpq_poly([5, 0, -30, 0, 33])            # minimal polynomial of s
X = fmpq_poly([0, 1])
RM = fmpq_poly([30, 0, -33]) / 33              # t^2 as an element of Q(s)


def _red(p):
    return p % MS


def _inv_s(p):
    """inverse in Q(s) by the extended Euclidean algorithm."""
    g, u, v = p.xgcd(MS)
    assert g.degree() == 0 and g != 0, "not invertible in Q(s)"
    return _red(u / g)


class K:
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a = _red(fmpq_poly(a) if not isinstance(a, fmpq_poly) else a)
        self.b = _red(fmpq_poly(b) if not isinstance(b, fmpq_poly) else b)

    @staticmethod
    def lift(v):
        return v if isinstance(v, K) else K(fmpq_poly([v]) if not isinstance(v, fmpq_poly) else v)

    def __add__(self, o):
        o = K.lift(o)
        return K(self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __neg__(self):
        return K(-self.a, -self.b)

    def __sub__(self, o):
        o = K.lift(o)
        return K(self.a - o.a, self.b - o.b)

    def __rsub__(self, o):
        return K.lift(o) - self

    def __mul__(self, o):
        if not isinstance(o, K):
            o = fmpq(o) if not isinstance(o, fmpq_poly) else o
            return K(self.a * o, self.b * o)
        aa = _red(self.a * o.a)
        bb = _red(self.b * o.b)
        return K(aa + _red(bb * RM), self.a * o.b + self.b * o.a)

    __rmul__ = __mul__

    def inv(self):
        n = _red(_red(self.a * self.a) - _red(_red(self.b * self.b) * RM))     # norm to Q(s)
        ni = _inv_s(n)
        return K(_red(self.a * ni), _red(-self.b * ni))

    def __truediv__(self, o):
        return self * K.lift(o).inv()

    def __rtruediv__(self, o):
        return K.lift(o) * self.inv()

    def __pow__(self, n):
        r, x = K(1), self
        while n:
            if n & 1:
                r = r * x
            x = x * x
            n >>= 1
        return r

    def is_zero(self):
        return self.a == 0 and self.b == 0

    def __eq__(self, o):
        return (self - K.lift(o)).is_zero()

    def coeffs(self):
        """8 rational coordinates: a_0..a_3, b_0..b_3 (a = sum a_k s^k, b = sum b_k s^k)."""
        ca = [fmpq(c) for c in self.a.coeffs()] + [fmpq(0)] * 4
        cb = [fmpq(c) for c in self.b.coeffs()] + [fmpq(0)] * 4
        return ca[:4] + cb[:4]

    def height_bits(self):
        return max((max(abs(c.p).bit_length(), c.q.bit_length()) for c in self.coeffs()), default=0)

    def arb(self):
        s, t = SVAL(), TVAL()
        ev = lambda p: sum((arb(c) * s ** k for k, c in enumerate(p.coeffs())), arb(0))
        return ev(self.a) + ev(self.b) * t

    def __repr__(self):
        return f"K({self.a}, {self.b})"


def SVAL():
    return ((arb(15) + 2 * arb(15).sqrt()) / 33).sqrt()


def TVAL():
    return ((arb(15) - 2 * arb(15).sqrt()) / 33).sqrt()


S_ = K(X)                     # s
T_ = K(0, 1)                  # t
HALF = K(fmpq(1, 2))


def legendre6(x):
    """P_6(x) = (231 x^6 - 315 x^4 + 105 x^2 - 5)/16"""
    x2 = x * x
    return (x2 * x2 * x2 * 231 - x2 * x2 * 315 + x2 * 105 - 5) * fmpq(1, 16)


def lobatto7():
    """exact nodes th[0..6] on [0, 1] and weights w[0..6] in K."""
    xs = [K(-1), -S_, -T_, K(0), T_, S_, K(1)]
    th = [(x + 1) * fmpq(1, 2) for x in xs]
    w = [(legendre6(x) * legendre6(x) * 42).inv() for x in xs]
    return th, w


if __name__ == "__main__":
    ctx.dps = 30
    th, w = lobatto7()
    print("nodes", [str(v.arb()) for v in th])
    tot = K(0)
    for v in w:
        tot = tot + v
    assert tot == 1, tot
    for k in range(12):         # degree 11 exactness of the rule
        q = K(0)
        for x, wi in zip(th, w):
            q = q + wi * x ** k
        assert q == K(fmpq(1, k + 1)), (k, q)
    print("Lobatto-7 rule exact for x^k, k = 0..11 (in K); weights", [str(v.arb()) for v in w])
