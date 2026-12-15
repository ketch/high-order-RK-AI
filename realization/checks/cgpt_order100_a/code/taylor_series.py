"""Lazy power series and the three test systems S1, S2, S3 (from check A of order 60, taylor.py there)."""
import sys
import time

from flint import arb, arb_mat, ctx, fmpq


class Ser:
    """Lazily computed power series; coefficients cached."""
    def __init__(self):
        self.c = []

    def coef(self, n):
        while len(self.c) <= n:
            self.c.append(self._next(len(self.c)))
        return self.c[n]


class Var(Ser):
    def _next(self, n):
        raise RuntimeError("coefficient %d of a variable not yet set" % n)


class Const(Ser):
    def __init__(self, v):
        super().__init__(); self.v = v

    def _next(self, n):
        return self.v if n == 0 else arb(0)


class Add(Ser):
    def __init__(self, *terms):          # terms: (scalar, series)
        super().__init__(); self.t = terms

    def _next(self, n):
        s = arb(0)
        for a, x in self.t:
            s += a * x.coef(n)
        return s


class Mul(Ser):
    def __init__(self, x, y):
        super().__init__(); self.x, self.y = x, y

    def _next(self, n):
        s = arb(0)
        for k in range(n + 1):
            s += self.x.coef(k) * self.y.coef(n - k)
        return s


class Recip(Ser):
    def __init__(self, g):
        super().__init__(); self.g = g

    def _next(self, n):
        if n == 0:
            return 1 / self.g.coef(0)
        s = arb(0)
        for k in range(1, n + 1):
            s += self.g.coef(k) * self.coef(n - k)
        return -s / self.g.coef(0)


class Exp(Ser):
    def __init__(self, g):
        super().__init__(); self.g = g

    def _next(self, n):
        if n == 0:
            return self.g.coef(0).exp()
        s = arb(0)
        for k in range(1, n + 1):
            s += k * self.g.coef(k) * self.coef(n - k)
        return s / n


def q(a, b=1):
    return arb(fmpq(a, b))


def system(name, y):
    y1, y2, y3 = y
    one = Const(arb(1))
    if name == "S1":
        return [Add((q(1), one), (q(1), Mul(y2, y3)), (q(-1, 2), Mul(y1, Mul(y1, y1)))),
                Add((q(1), Mul(y1, y3)), (q(-2), Mul(y2, y2)), (q(1, 3), one)),
                Add((q(1), y2), (q(-1), Mul(y1, Mul(y2, y3))))]
    if name == "S2":
        r = Recip(Add((q(1), one), (q(1), y1), (q(2), y2)))
        return [r, Add((q(1), Mul(y1, y3)), (q(-1), y2)),
                Mul(r, Recip(Add((q(1), one), (q(1), y3))))]
    if name == "S3":
        return [Add((q(1), Exp(y2)), (q(-1), y3)), Add((q(1), Mul(y1, y3)), (q(1, 5), one)),
                Recip(Add((q(2), one), (q(1), Mul(y1, y1))))]
    raise ValueError(name)


# initial values (converted to arb at run time, after the precision is set)
Y0Q = {"S1": ((1, 3), (-2, 7), (1, 2)), "S2": ((1, 5), (1, 4), (-1, 3)), "S3": ((-1, 2), (1, 6), (2, 9))}


