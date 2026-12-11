"""Arithmetic in a number field K = Q[x]/(g) (g irreducible over Q) and generic Gaussian elimination,
for env_q.py when a special node is algebraic of degree > 1."""
from flint import fmpq, fmpq_poly

MOD = None   # the defining polynomial g (fmpq_poly)


def _coerce(a):
    if isinstance(a, NF):
        return a.p
    if isinstance(a, fmpq_poly):
        return a
    return fmpq_poly([a])


class NF:
    __slots__ = ("p",)

    def __init__(self, p):
        if not isinstance(p, fmpq_poly):
            p = fmpq_poly([p])
        self.p = p % MOD if p.degree() >= MOD.degree() else p

    def __add__(self, b): return NF(self.p + _coerce(b))
    __radd__ = __add__

    def __sub__(self, b): return NF(self.p - _coerce(b))

    def __rsub__(self, b): return NF(_coerce(b) - self.p)

    def __mul__(self, b): return NF(self.p * _coerce(b))
    __rmul__ = __mul__

    def __neg__(self): return NF(-self.p)

    def inv(self):
        g, s, t = self.p.xgcd(MOD)
        assert g.degree() == 0 and not g.is_zero(), "division by zero in K"
        return NF(s / g[0])

    def __truediv__(self, b):
        if not isinstance(b, NF):
            return NF(self.p / fmpq(b) if not isinstance(b, fmpq) else self.p / b)
        return self * b.inv()

    def __rtruediv__(self, b): return NF(_coerce(b)) * self.inv()

    def __eq__(self, b):
        return (self.p - _coerce(b)).is_zero()

    def __ne__(self, b): return not self.__eq__(b)

    def __hash__(self): return hash(str(self.p))

    def __bool__(self): return not self.p.is_zero()

    def __repr__(self): return f"NF({self.p})"


def to_nf(a):
    return a if isinstance(a, NF) else NF(fmpq_poly([a]))


def gen():
    return NF(fmpq_poly([0, 1]))


def rref_generic(rows, ncols):
    M = [list(r) for r in rows]
    piv = []
    r = 0
    nr = len(M)
    for c in range(ncols):
        if r == nr:
            break
        p = next((i for i in range(r, nr) if M[i][c] != 0), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        iv = 1 / M[r][c] if not isinstance(M[r][c], NF) else M[r][c].inv()
        M[r] = [x * iv for x in M[r]]
        for i in range(nr):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        piv.append(c)
        r += 1
    return M[:r], piv


def det_generic(rows):
    M = [list(r) for r in rows]
    n = len(M)
    d = to_nf(1)
    for c in range(n):
        p = next((i for i in range(c, n) if M[i][c] != 0), None)
        if p is None:
            return to_nf(0)
        if p != c:
            M[c], M[p] = M[p], M[c]
            d = -d
        d = d * M[c][c]
        iv = M[c][c].inv() if isinstance(M[c][c], NF) else 1 / M[c][c]
        for i in range(c + 1, n):
            if M[i][c] != 0:
                f = M[i][c] * iv
                M[i] = [a - f * b for a, b in zip(M[i], M[c])]
    return d


# polynomials over K: lists of NF, low degree first
def ptrim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return a


def pmod(a, b):
    a = ptrim(a)
    b = ptrim(b)
    ivb = b[-1].inv()
    while len(a) >= len(b):
        q = a[-1] * ivb
        s = len(a) - len(b)
        for j in range(len(b)):
            a[s + j] = a[s + j] - q * b[j]
        a = ptrim(a)
    return a


def pgcd(a, b):
    a, b = ptrim(a), ptrim(b)
    while b:
        a, b = b, pmod(a, b)
    if a:
        iv = a[-1].inv()
        a = [x * iv for x in a]
    return a


def pdiv_lin(a, r):
    """quotient of a by (y - r) (synthetic division)"""
    n = len(a) - 1
    q = [None] * n
    q[n - 1] = a[n]
    for i in range(n - 1, 0, -1):
        q[i - 1] = a[i] + r * q[i]
    return q


def peval(a, r):
    s = to_nf(0)
    for c in reversed(a):
        s = s * r + c
    return s


def interpolate(xs, ys):
    n = len(xs)
    poly = [to_nf(0)] * n
    for i in range(n):
        num = [to_nf(1)]
        den = to_nf(1)
        for j in range(n):
            if j == i:
                continue
            num = [to_nf(0)] + num
            for d in range(len(num) - 1):
                num[d] = num[d] - xs[j] * num[d + 1]
            den = den * (xs[i] - xs[j])
        c = ys[i] * den.inv()
        for d in range(n):
            poly[d] = poly[d] + c * num[d]
    return poly
