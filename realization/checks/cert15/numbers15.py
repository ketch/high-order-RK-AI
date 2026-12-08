"""Number types for the check of cert15 (own code): balls with integer midpoint and radius, prime fields.
Ball: the set |x - m 2^-P| <= r 2^-P, m and r integers.  Every operation returns a ball that contains all exact results."""
from fractions import Fraction
from math import isqrt

P = 1200
ONE = 1 << P


def _cdiv(a, b):
    return -((-a) // b)


class Ball:
    __slots__ = ("m", "r")

    def __init__(self, m, r=0):
        self.m, self.r = m, r

    @staticmethod
    def of(x):
        if isinstance(x, Ball):
            return x
        if isinstance(x, int):
            return Ball(x << P, 0)
        if isinstance(x, Fraction):
            q, rem = divmod(x.numerator << P, x.denominator)
            return Ball(q, 1 if rem else 0)
        raise TypeError(type(x))

    def __add__(s, o):
        if isinstance(o, int) and o == 0:
            return s
        if not isinstance(o, (Ball, int, Fraction)):
            return NotImplemented
        o = Ball.of(o)
        return Ball(s.m + o.m, s.r + o.r)
    __radd__ = __add__

    def __neg__(s):
        return Ball(-s.m, s.r)

    def __sub__(s, o):
        return s + (-Ball.of(o))

    def __rsub__(s, o):
        return Ball.of(o) + (-s)

    def __mul__(s, o):
        if isinstance(o, int):
            return Ball(s.m * o, s.r * abs(o))
        if not isinstance(o, (Ball, Fraction)):
            return NotImplemented
        o = Ball.of(o)
        e = abs(s.m) * o.r + abs(o.m) * s.r + s.r * o.r
        return Ball((s.m * o.m) >> P, (e >> P) + 2)      # +1 rounding of e, +1 rounding of the midpoint
    __rmul__ = __mul__

    def inv(s):
        a = abs(s.m)
        if a <= s.r:
            raise ZeroDivisionError("ball contains 0")
        return Ball((1 << (2 * P)) // s.m, _cdiv(s.r << (2 * P), a * (a - s.r)) + 1)

    def __truediv__(s, o):
        return s * Ball.of(o).inv()

    def __rtruediv__(s, o):
        return Ball.of(o) * s.inv()

    def has0(s):
        return abs(s.m) <= s.r

    def low(s):
        """lower bound of |x| as a float (rounded, for printing and for the choice of pivots only)"""
        return float(Fraction(max(abs(s.m) - s.r, 0), ONE))

    def up(s):
        return float(Fraction(abs(s.m) + s.r, ONE))

    def __float__(s):
        return float(Fraction(s.m, ONE))


def sqrt_ball(n):
    return Ball(isqrt(n << (2 * P)), 1)


def make_field(p):
    class Fp:
        __slots__ = ("v",)
        mod = p

        def __init__(self, v):
            self.v = v % p

        @staticmethod
        def of(x):
            if isinstance(x, Fp):
                return x
            if isinstance(x, int):
                return Fp(x)
            return Fp(x.numerator * pow(x.denominator, -1, p))

        def __add__(s, o): return Fp(s.v + Fp.of(o).v)
        __radd__ = __add__
        def __neg__(s): return Fp(-s.v)
        def __sub__(s, o): return Fp(s.v - Fp.of(o).v)
        def __rsub__(s, o): return Fp(Fp.of(o).v - s.v)
        def __mul__(s, o): return Fp(s.v * Fp.of(o).v)
        __rmul__ = __mul__

        def inv(s):
            if s.v == 0:
                raise ZeroDivisionError("0 in F_p")
            return Fp(pow(s.v, -1, p))

        def __truediv__(s, o): return s * Fp.of(o).inv()
        def __rtruediv__(s, o): return Fp.of(o) * s.inv()
        def has0(s): return s.v == 0
        def low(s): return 1.0 if s.v else 0.0
        def up(s): return 1.0 if s.v else 0.0
        def __float__(s): return float(s.v)
    return Fp


if __name__ == "__main__":          # control of the ball operations against exact rational arithmetic
    import random
    rnd = random.Random(1)
    n = 0
    for _ in range(4000):
        def rb():
            m = rnd.randrange(-(1 << (P + rnd.randrange(-900, 12))), 1 << (P + rnd.randrange(-900, 12)))
            r = rnd.choice([0, 1, rnd.randrange(1 << 60), abs(m) // rnd.choice([3, 1 << 40])])
            x = Fraction(m + rnd.choice([-r, r, rnd.randrange(-r, r + 1)]), ONE)
            return Ball(m, r), x
        (a, x), (b, y) = rb(), rb()
        res = [(a + b, x + y), (a - b, x - y), (a * b, x * y), (a * 7, 7 * x), (a * Fraction(3, 7), x * Fraction(3, 7))]
        if not b.has0():
            res.append((a / b, x / y))
        for c, z in res:
            assert abs(z * ONE - c.m) <= c.r
            n += 1
    s = sqrt_ball(21)
    assert (s.m - 1) ** 2 < 21 << (2 * P) < (s.m + 1) ** 2
    print("ball operations that contain the exact result:", n, "; sqrt 21 enclosed")
