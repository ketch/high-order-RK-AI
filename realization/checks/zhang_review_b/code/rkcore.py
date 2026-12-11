"""Core routines for check B of the Zhang-archive review (written from scratch for this check).

- read_tableau(path): reads 'a i j value' / 'b i value' files (decimals, scientific notation or p/q), returns
  s, A, b as lists of Fractions (A full s x s, zero where not given).
- trees(nmax): all rooted trees with at most nmax vertices; each tree is (children ids, size, gamma).
- FixedPoint: Python-integer fixed-point arithmetic with D decimal digits (scale S = 10**D).
- phi_all(...): stage vectors Phi(t) (Phi(leaf) = 1, Phi([t1..tm]) = prod_i A Phi(t_i)) in fixed point.
- span routines: greedy modified Gram-Schmidt (two passes) in fixed point, reporting the smallest accepted and
  the largest rejected relative residual, so that each rank decision shows its gap.
"""
from fractions import Fraction
from math import isqrt
import sys


def read_tableau(path):
    A_entries, b_entries = {}, {}
    s = 0
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split()
            if parts[0] == 'a':
                i, j = int(parts[1]), int(parts[2])
                A_entries[(i, j)] = Fraction(parts[3])
                s = max(s, i, j)
            elif parts[0] == 'b':
                i = int(parts[1])
                b_entries[i] = Fraction(parts[2])
                s = max(s, i)
            else:
                raise ValueError('unexpected line in %s: %r' % (path, line[:60]))
    A = [[Fraction(0)] * s for _ in range(s)]
    for (i, j), v in A_entries.items():
        A[i - 1][j - 1] = v
    b = [b_entries.get(i + 1, Fraction(0)) for i in range(s)]
    return s, A, b


def trees(nmax):
    """Rooted trees with at most nmax vertices, ordered by size. Returns list of (children, size, gamma)."""
    T = [((), 1, 1)]
    by_size = {1: [0]}
    first_of_size = {1: 0}
    for n in range(2, nmax + 1):
        new = []

        def gen(rem, maxid):
            # non-increasing tuples of ids <= maxid whose sizes sum to rem
            if rem == 0:
                yield ()
                return
            for tid in range(maxid, -1, -1):
                sz = T[tid][1]
                if sz <= rem:
                    for rest in gen(rem - sz, tid):
                        yield (tid,) + rest

        top = len(T) - 1
        for ch in gen(n - 1, top):
            g = n
            for c in ch:
                g *= T[c][2]
            new.append((ch, n, g))
        first_of_size[n] = len(T)
        by_size[n] = list(range(len(T), len(T) + len(new)))
        T.extend(new)
    return T, by_size


class FixedPoint:
    def __init__(self, D):
        self.D = D
        self.S = 10 ** D

    def fx(self, q):
        """Fraction -> fixed-point int (rounded)."""
        q = Fraction(q)
        num = q.numerator * self.S
        den = q.denominator
        return (2 * num + den) // (2 * den)

    def mul(self, x, y):
        return (x * y + self.S // 2) // self.S

    def tostr(self, x, digits=3):
        # x is a fixed-point int; return float-like string even for tiny values
        if x == 0:
            return '0'
        sgn = '-' if x < 0 else ''
        x = abs(x)
        e = len(str(x)) - 1 - self.D
        mant = x / 10 ** (len(str(x)) - 1)
        return '%s%.*fe%d' % (sgn, digits - 1, mant, e)


def phi_all(fp, A, T, nmax):
    """Phi(t) and A Phi(t) for all trees with size <= nmax, in fixed point (lists of ints)."""
    s = len(A)
    Af = [[fp.fx(A[i][j]) for j in range(s)] for i in range(s)]
    nz = [[j for j in range(s) if Af[i][j] != 0] for i in range(s)]
    S = fp.S
    one = [S] * s
    Phi, APhi = [], []
    for (ch, n, g) in T:
        if n > nmax:
            break
        if not ch:
            v = one[:]
        else:
            v = APhi[ch[0]][:]
            for c in ch[1:]:
                w = APhi[c]
                v = [(v[i] * w[i] + S // 2) // S for i in range(s)]
        Phi.append(v)
        APhi.append([(sum(Af[i][j] * v[j] for j in nz[i]) + S // 2) // S for i in range(s)])
    return Phi, APhi, Af


def order_defects(fp, b, Phi, T, nmax):
    """max |b Phi(t) - 1/gamma(t)| per tree size (as fixed-point ints)."""
    s = len(b)
    bf = [fp.fx(x) for x in b]
    S = fp.S
    worst = {}
    for k, (ch, n, g) in enumerate(T):
        if n > nmax:
            break
        val = (sum(bf[i] * Phi[k][i] for i in range(s)) + S // 2) // S
        d = abs(val - fp.fx(Fraction(1, g)))
        if d > worst.get(n, -1):
            worst[n] = d
    return worst


class Span:
    """Greedy orthonormal basis (fixed point) with record of the residual gap."""

    def __init__(self, fp, tol_exp=-40):
        self.fp = fp
        self.Q = []
        self.tol = 10 ** (fp.D + tol_exp)  # relative residual threshold, in fixed point
        self.min_acc = None
        self.max_rej = 0

    def _proj(self, w):
        S = self.fp.S
        for _ in range(2):
            for q in self.Q:
                d = (sum(a * c for a, c in zip(q, w)) + S // 2) // S
                if d:
                    w = [a - (d * c + S // 2) // S for a, c in zip(w, q)]
        return w

    def residual(self, v):
        """relative residual of v against the span (fixed point), and the projected vector"""
        S = self.fp.S
        nrm = isqrt(sum(x * x for x in v))
        if nrm == 0:
            return 0, None
        # scale by max(|v|, 1): vectors of norm below 1 are not blown up, so a vector that is zero
        # up to the data error (about 1e-95) gets a tiny residual and is rejected
        nrm = max(nrm, S)
        w = [(x * S) // nrm for x in v]
        w = self._proj(w)
        r = isqrt(sum(x * x for x in w))
        return r, w

    def add(self, v):
        r, w = self.residual(v)
        S = self.fp.S
        if r > self.tol:
            self.Q.append([(x * S) // r for x in w])
            self.min_acc = r if self.min_acc is None else min(self.min_acc, r)
            return True
        self.max_rej = max(self.max_rej, r)
        return False

    def dim(self):
        return len(self.Q)

    def gap(self):
        fp = self.fp
        return (fp.tostr(self.min_acc) if self.min_acc is not None else '-', fp.tostr(self.max_rej))


def check_gap(span, label, lo=-30, hi=-60):
    """Fail fast if a rank decision is not clear: accepted residuals must exceed 10^lo,
    rejected residuals must stay below 10^hi."""
    fp = span.fp
    if span.min_acc is not None and span.min_acc < 10 ** (fp.D + lo):
        raise RuntimeError('%s: smallest accepted residual %s too small' % (label, fp.tostr(span.min_acc)))
    if span.max_rej > 10 ** (fp.D + hi):
        raise RuntimeError('%s: largest rejected residual %s too large' % (label, fp.tostr(span.max_rej)))


if __name__ == '__main__':
    T, by = trees(int(sys.argv[1]) if len(sys.argv) > 1 else 12)
    print([len(by[n]) for n in sorted(by)])
