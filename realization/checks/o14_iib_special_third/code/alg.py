"""Finite etale algebras F_p[k]/(h) with numpy (own code).

Elements are numpy int64 vectors of length n = deg h (ascending coefficients).  p must satisfy
n * p^2 < 2^63 (p ~ 10^6 and n up to ~10^6 is fine).  Polynomials are numpy arrays (ascending).
"""
import numpy as np


def trim(a):
    a = np.asarray(a, dtype=np.int64)
    i = len(a)
    while i > 0 and a[i - 1] == 0:
        i -= 1
    return a[:i]


def pmul(a, b, p):
    if len(a) == 0 or len(b) == 0:
        return np.zeros(0, dtype=np.int64)
    if min(len(a), len(b)) * p * p >= 2**62:
        raise OverflowError
    return trim(np.convolve(a, b) % p)


def pdivmod(a, b, p):
    a = trim(np.array(a, dtype=np.int64) % p)
    b = trim(np.array(b, dtype=np.int64) % p)
    assert len(b) > 0
    inv = pow(int(b[-1]), p - 2, p)
    db = len(b) - 1
    if len(a) <= db:
        return np.zeros(0, dtype=np.int64), a
    q = np.zeros(len(a) - db, dtype=np.int64)
    a = a.copy()
    for i in range(len(a) - 1, db - 1, -1):
        cf = (int(a[i]) * inv) % p
        if cf:
            q[i - db] = cf
            a[i - db:i + 1] = (a[i - db:i + 1] - cf * b) % p
    return trim(q), trim(a[:db])


def pgcd(a, b, p):
    a = trim(np.array(a, dtype=np.int64) % p)
    b = trim(np.array(b, dtype=np.int64) % p)
    while len(b):
        a, b = b, pdivmod(a, b, p)[1]
    if len(a):
        a = (a * pow(int(a[-1]), p - 2, p)) % p
    return a


def pxgcd(a, b, p):
    """returns g, s with s*a = g mod b (g monic)."""
    r0, r1 = trim(np.array(a, dtype=np.int64) % p), trim(np.array(b, dtype=np.int64) % p)
    s0, s1 = np.array([1], dtype=np.int64), np.zeros(0, dtype=np.int64)
    while len(r1):
        q, r = pdivmod(r0, r1, p)
        r0, r1 = r1, r
        qs = pmul(q, s1, p)
        n = max(len(s0), len(qs))
        s2 = np.zeros(n, dtype=np.int64)
        s2[:len(s0)] += s0
        s2[:len(qs)] -= qs
        s0, s1 = s1, trim(s2 % p)
    if len(r0) == 0:
        return r0, s0
    lc = pow(int(r0[-1]), p - 2, p)
    return (r0 * lc) % p, (s0 * lc) % p


def pderiv(a, p):
    a = np.asarray(a, dtype=np.int64)
    if len(a) <= 1:
        return np.zeros(0, dtype=np.int64)
    return trim((a[1:] * np.arange(1, len(a), dtype=np.int64)) % p)


def is_squarefree(h, p):
    return len(pgcd(h, pderiv(h, p), p)) == 1


class Algebra:
    def __init__(self, h, p):
        self.p = p
        h = trim(np.array(h, dtype=np.int64) % p)
        lc = pow(int(h[-1]), p - 2, p)
        self.h = (h * lc) % p  # monic
        self.n = n = len(self.h) - 1
        # R[i] = x^(n+i) mod h, i = 0..n-2
        R = np.zeros((max(n - 1, 1), n), dtype=np.int64)
        cur = (-self.h[:n]) % p  # x^n mod h
        for i in range(n - 1):
            R[i] = cur
            top = cur[-1]
            nxt = np.zeros(n, dtype=np.int64)
            nxt[1:] = cur[:-1]
            nxt = (nxt - top * self.h[:n]) % p
            cur = nxt
        self.R = R

    def elt(self, v):
        if isinstance(v, Elt):
            return v
        if isinstance(v, (int, np.integer)):
            a = np.zeros(self.n, dtype=np.int64)
            a[0] = int(v) % self.p
            return Elt(self, a)
        v = np.array(v, dtype=np.int64) % self.p
        if len(v) > self.n:
            v = pdivmod(v, self.h, self.p)[1]
        a = np.zeros(self.n, dtype=np.int64)
        a[:len(v)] = v
        return Elt(self, a)

    def reduce_full(self, prod):
        n, p = self.n, self.p
        out = np.zeros(n, dtype=np.int64)
        m = min(len(prod), n)
        out[:m] = prod[:m]
        if len(prod) > n:
            hi = prod[n:] % p
            # chunked to avoid overflow: each partial sum < len*p^2
            out = (out + (hi @ self.R[:len(hi)]) % p) % p
        return out % p

    def gen(self):
        return self.elt([0, 1]) if self.n > 1 else self.elt(pdivmod([0, 1], self.h, self.p)[1])


class Elt:
    __slots__ = ('A', 'a')

    def __init__(self, A, a):
        self.A = A
        self.a = a

    def _c(self, o):
        return o if isinstance(o, Elt) else self.A.elt(o)

    @staticmethod
    def _ok(o):
        return isinstance(o, (Elt, int, np.integer))

    def __add__(self, o):
        if not Elt._ok(o):
            return NotImplemented
        o = self._c(o)
        return Elt(self.A, (self.a + o.a) % self.A.p)
    __radd__ = __add__

    def __sub__(self, o):
        if not Elt._ok(o):
            return NotImplemented
        o = self._c(o)
        return Elt(self.A, (self.a - o.a) % self.A.p)

    def __rsub__(self, o):
        if not Elt._ok(o):
            return NotImplemented
        return self._c(o) - self

    def __neg__(self):
        return Elt(self.A, (-self.a) % self.A.p)

    def __mul__(self, o):
        if not Elt._ok(o):
            return NotImplemented
        if isinstance(o, (int, np.integer)):
            return Elt(self.A, (self.a * (int(o) % self.A.p)) % self.A.p)
        o = self._c(o)
        prod = np.convolve(self.a, o.a) % self.A.p
        return Elt(self.A, self.A.reduce_full(prod))
    __rmul__ = __mul__

    def __pow__(self, e):
        r = self.A.elt(1)
        b = self
        while e:
            if e & 1:
                r = r * b
            b = b * b
            e >>= 1
        return r

    def iszero(self):
        return not self.a.any()

    def __bool__(self):
        return not self.iszero()

    def gcd_with_h(self):
        return pgcd(self.a, self.A.h, self.A.p)

    def is_unit(self):
        return len(self.gcd_with_h()) == 1

    def inv(self):
        g, s = pxgcd(self.a, self.A.h, self.A.p)
        if len(g) != 1:
            raise ZeroDivisionError('not a unit')
        return self.A.elt(s)

    def __truediv__(self, o):
        if isinstance(o, (int, np.integer)):
            return self * pow(int(o) % self.A.p, self.A.p - 2, self.A.p)
        return self * self._c(o).inv()


def det_berkowitz(M, one, zero):
    """Division-free determinant (Berkowitz / Samuelson) over a commutative ring."""
    n = len(M)
    # vector of char poly coefficients
    C = [one, -M[0][0]]
    for r in range(1, n):
        # build Toeplitz column for leading (r+1)x(r+1) block
        R = [M[r][j] for j in range(r)]          # row r, cols < r
        Ccol = [M[i][r] for i in range(r)]       # col r, rows < r
        A = [[M[i][j] for j in range(r)] for i in range(r)]
        a = M[r][r]
        t = [one, -a]
        # R A^i C
        v = Ccol
        for i in range(r):
            s = zero
            for j in range(r):
                s = s + R[j] * v[j]
            t.append(-s)
            if i < r - 1:
                v = [sum((A[ii][jj] * v[jj] for jj in range(r)), zero) for ii in range(r)]
        # multiply Toeplitz (lower triangular from t) with C
        newC = []
        for i in range(len(C) + 1):
            s = zero
            for j in range(len(C)):
                if 0 <= i - j < len(t):
                    s = s + t[i - j] * C[j]
            newC.append(s)
        C = newC
    d = C[n]
    return d if n % 2 == 0 else -d


class Jet:
    """Sparse first-order jets: value v and gradient dict {index: value}."""
    __slots__ = ('v', 'g')

    def __init__(self, v, g=None):
        self.v = v
        self.g = g or {}

    def __add__(self, o):
        if isinstance(o, Jet):
            g = dict(self.g)
            for i, a in o.g.items():
                g[i] = g[i] + a if i in g else a
            return Jet(self.v + o.v, g)
        return Jet(self.v + o, self.g)
    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v, {i: -a for i, a in self.g.items()})

    def __sub__(self, o):
        return self + (-o)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if isinstance(o, Jet):
            g = {i: a * o.v for i, a in self.g.items()}
            for i, a in o.g.items():
                t = self.v * a
                g[i] = g[i] + t if i in g else t
            return Jet(self.v * o.v, g)
        return Jet(self.v * o, {i: a * o for i, a in self.g.items()})
    __rmul__ = __mul__

    def __pow__(self, e):
        assert e >= 1
        r = self
        for _ in range(e - 1):
            r = r * self
        return r

    def d(self, i, zero):
        return self.g.get(i, zero)
