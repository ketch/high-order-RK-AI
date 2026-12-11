"""Quadratic extension L = K(s), s^2 = D (D in K = nf.MOD field), for lift.py when a special node is a root of
an irreducible quadratic over K. Elements u + v s with u, v in K (nf.NF). QE is a subclass of nf.NF so that the
generic elimination of nf.py / env_q.py (which tests isinstance(x, nf.NF) and calls .inv()) works unchanged, and
mixed operations NF op QE are dispatched to QE (Python gives the reflected method of a subclass priority)."""
from flint import fmpq, fmpq_poly
import nf

D = None   # nf.NF, the square of s


def _k(a):
    if isinstance(a, QE):
        raise TypeError
    if isinstance(a, nf.NF):
        return a
    return nf.NF(fmpq_poly([a]))


def lift(a):
    if isinstance(a, QE):
        return a
    return QE(_k(a), nf.to_nf(fmpq(0)))


class QE(nf.NF):
    __slots__ = ("u", "v")

    def __init__(self, u, v):
        self.u, self.v = u, v

    @property
    def p(self):
        raise TypeError("QE has no single polynomial")

    def __add__(self, b): b = lift(b); return QE(self.u + b.u, self.v + b.v)
    __radd__ = __add__

    def __sub__(self, b): b = lift(b); return QE(self.u - b.u, self.v - b.v)

    def __rsub__(self, b): b = lift(b); return QE(b.u - self.u, b.v - self.v)

    def __mul__(self, b):
        b = lift(b)
        return QE(self.u * b.u + self.v * b.v * D, self.u * b.v + self.v * b.u)
    __rmul__ = __mul__

    def __neg__(self): return QE(-self.u, -self.v)

    def inv(self):
        n = self.u * self.u - self.v * self.v * D
        ni = n.inv()
        return QE(self.u * ni, -self.v * ni)

    def __truediv__(self, b): return self * lift(b).inv()

    def __rtruediv__(self, b): return lift(b) * self.inv()

    def __eq__(self, b):
        b = lift(b)
        return self.u == b.u and self.v == b.v

    def __ne__(self, b): return not self.__eq__(b)

    def __hash__(self): return hash((str(self.u.p), str(self.v.p)))

    def __bool__(self): return bool(self.u) or bool(self.v)

    def __repr__(self): return f"QE({self.u.p}, {self.v.p})"


def gen():
    return QE(nf.to_nf(fmpq(0)), nf.to_nf(fmpq(1)))


def convert_state(S):
    S.c = [lift(x) for x in S.c]
    S.NU = [[lift(x) for x in r] for r in S.NU]
    S.R = [[lift(x) for x in r] for r in S.R]
    S.A = [[lift(x) for x in r] for r in S.A]
    S.eta = [lift(x) for x in S.eta]
