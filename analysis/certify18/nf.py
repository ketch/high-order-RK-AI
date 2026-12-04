"""Exact arithmetic in an absolute number field F = Q[x]/(m(x)) with a chosen real embedding (certifier18).

An element is an fmpq_poly of degree < deg m, reduced mod m. The real embedding is fixed by an Arb ball
`root` that contains exactly one real root of m (checked at construction by a sign change and a derivative
bound, see check_root). Lobatto field K: the 7-point Lobatto nodes on [-1, 1] are 0, +-s, +-t with
s^2 = (15 + 2 sqrt 15)/33, t^2 = (15 - 2 sqrt 15)/33; K = Q(s, t) = Q(g), g = s + 2 t (degree 8), with
s, t > 0 in the embedding used throughout. K is built here from the tower in analysis/certify19/knf.py.
"""
from fractions import Fraction

from flint import fmpq, fmpq_poly, fmpz_poly, arb, ctx, fmpq_mat


def peval(p, x):
    """Horner evaluation of an fmpq_poly at an arb (exact coefficients, ball arithmetic)."""
    r = arb(0)
    for i in range(p.degree(), -1, -1):
        c = p[i]
        r = r * x + arb(c.p) / arb(c.q)
    return r


class NF:
    def __init__(self, m, root):
        self.m = fmpq_poly(m)
        self.deg = self.m.degree()
        self.root = root          # arb ball isolating the real root of the embedding

    def __call__(self, v):
        if isinstance(v, NFE):
            return v
        if isinstance(v, Fraction):
            v = fmpq(v.numerator, v.denominator)
        return NFE(self, fmpq_poly([v]))

    def gen(self):
        return NFE(self, fmpq_poly([0, 1]) % self.m)

    def from_poly(self, p):
        return NFE(self, fmpq_poly(p) % self.m)


class NFE:
    __slots__ = ("F", "p")

    def __init__(self, F, p):
        self.F = F
        self.p = p

    def _c(self, o):
        if isinstance(o, NFE):
            return o.p
        if isinstance(o, Fraction):
            o = fmpq(o.numerator, o.denominator)
        return fmpq_poly([o])

    def __add__(self, o):
        return NFE(self.F, self.p + self._c(o))

    __radd__ = __add__

    def __sub__(self, o):
        return NFE(self.F, self.p - self._c(o))

    def __rsub__(self, o):
        return NFE(self.F, self._c(o) - self.p)

    def __neg__(self):
        return NFE(self.F, -self.p)

    def __mul__(self, o):
        if isinstance(o, NFE):
            return NFE(self.F, (self.p * o.p) % self.F.m)
        return NFE(self.F, self.p * self._c(o))

    __rmul__ = __mul__

    def inv(self):
        assert not self.is_zero(), "division by zero in F"
        g, u, v = self.p.xgcd(self.F.m)
        assert g.degree() == 0
        return NFE(self.F, (u / g) % self.F.m)

    def __truediv__(self, o):
        if isinstance(o, NFE):
            return self * o.inv()
        return NFE(self.F, self.p / self._c(o)[0])

    def __rtruediv__(self, o):
        return NFE(self.F, self._c(o)) * self.inv()

    def __pow__(self, n):
        r = NFE(self.F, fmpq_poly([1]))
        b = self
        while n:
            if n & 1:
                r = r * b
            b = b * b
            n >>= 1
        return r

    def is_zero(self):
        return self.p.degree() < 0 or self.p == 0

    def __eq__(self, o):
        return (self - o).is_zero()

    def arb(self):
        return peval(self.p, self.F.root)

    def height_bits(self):
        cs = [self.p[i] for i in range(self.p.degree() + 1)]
        return max([max(abs(c.p).bit_length(), c.q.bit_length()) for c in cs] + [0])

    def __repr__(self):
        return f"NFE({self.arb()})"


def check_root(m, ball):
    """True if m has exactly one real root in the ball: m changes sign at the endpoints and m' has no
    zero on the ball (enclosure of m' excludes 0)."""
    m = fmpq_poly(m)
    lo = arb(ball.mid()) - arb(ball.rad())
    hi = arb(ball.mid()) + arb(ball.rad())
    a, b = peval(m, lo), peval(m, hi)
    sign_change = (a < 0 and b > 0) or (a > 0 and b < 0)
    d = peval(m.derivative(), ball)
    return bool(sign_change and not d.contains(0))


def lobatto_field(dps=130):
    """K = Q(g), g = s + 2t. Returns (K, s, t) with s, t as elements of K."""
    import sys
    import os
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "certify19"))
    from knf import K as KT   # tower arithmetic: a + b t, a, b in Q(s)
    S = KT(fmpq_poly([0, 1]), fmpq_poly([]))
    T = KT(fmpq_poly([]), fmpq_poly([1]))
    g = S + T * 2
    pw = [KT(fmpq_poly([1]), fmpq_poly([]))]
    for _ in range(8):
        pw.append(pw[-1] * g)

    def co(e):
        a, b = e.a, e.b
        return [a[i] if i <= a.degree() else fmpq(0) for i in range(4)] + \
               [b[i] if i <= b.degree() else fmpq(0) for i in range(4)]

    B = fmpq_mat([co(p) for p in pw[:8]]).transpose()          # columns: coordinates of g^k
    # minimal polynomial: g^8 = sum_k x_k g^k
    x = B.solve(fmpq_mat([[v] for v in co(pw[8])]))
    m = fmpq_poly([-x[k, 0] for k in range(8)] + [1])
    ctx.dps = dps
    sv = arb(2 * 15 + 4 * arb(15).sqrt()) / 66
    tv = arb(2 * 15 - 4 * arb(15).sqrt()) / 66
    gnum = sv.sqrt() + 2 * tv.sqrt()
    ball = arb(gnum.mid(), arb(10) ** (-(dps - 15)))
    assert check_root(m, ball), "root isolation failed"
    F = NF(m, ball)
    xs = B.solve(fmpq_mat([[v] for v in co(S)]))
    xt = B.solve(fmpq_mat([[v] for v in co(T)]))
    s = F.from_poly([xs[k, 0] for k in range(8)])
    t = F.from_poly([xt[k, 0] for k in range(8)])
    # checks: s^2, t^2 satisfy their equations; 33 s^4 - 30 s^2 + 5 = 0
    assert (s * s * s * s * 33 - s * s * 30 + 5).is_zero()
    r15 = (s * s * 33 - 15) / 2                                # sqrt 15 in Q(s)
    assert (r15 * r15 - 15).is_zero()
    assert (t * t * 33 - (r15 * (-2) + 15)).is_zero()
    return F, s, t


def lobatto7_exact(F, s, t):
    """nodes th[0..6] on [0, 1] and weights w[0..6] (sum 1) as elements of F."""
    one = F(1)
    xs = [-one, -s, -t, F(0), t, s, one]
    th = [(x + 1) / 2 for x in xs]

    def P6(x):
        x2 = x * x
        return (x2 * x2 * x2 * 231 - x2 * x2 * 315 + x2 * 105 - 5) / 16

    w = [(P6(x) * P6(x) * 42).inv() for x in xs]               # weights on [0, 1]: (2 / (42 P6^2)) / 2
    tot = F(0)
    for v in w:
        tot = tot + v
    assert (tot - 1).is_zero(), "weights do not sum to 1"
    return th, w


if __name__ == "__main__":
    F, s, t = lobatto_field()
    print("minimal polynomial of g = s + 2t:", F.m)
    print("s =", s.arb(), " t =", t.arb())
    th, w = lobatto7_exact(F, s, t)
    print("nodes:", [str(x.arb()) for x in th])
    print("weights:", [str(x.arb()) for x in w])
    # B(11) check: sum w th^k = 1/(k+1), k <= 11
    for k in range(12):
        acc = F(0)
        for x, v in zip(th, w):
            acc = acc + v * x ** k
        assert (acc - fmpq(1, k + 1)).is_zero(), k
    print("quadrature exact for degree <= 11 (exact check)")
