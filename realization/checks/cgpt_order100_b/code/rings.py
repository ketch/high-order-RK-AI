"""Rings for check B (order 100): residues modulo a prime, and real balls.

Every conversion of a rational number checks that its denominator is a unit, and every inversion checks that
its argument is a unit (mod p) or a ball that excludes 0.  So, modulo p, every computed value is the reduction
of the rational value computed by the same formulas (all intermediate rationals are p-integral), and in balls
every computed value is an enclosure of it.
"""
from flint import fmpq as Q, nmod, nmod_mat, arb, arb_mat, ctx


class ModP:
    kind = 'mod'

    def __init__(self, p):
        self.p = p
        self.zero, self.one = nmod(0, p), nmod(1, p)
        self.name = f'mod {p}'

    def __call__(self, q):
        if isinstance(q, nmod):
            return q
        q = Q(q)
        d = int(q.q) % self.p
        if d == 0:
            raise ZeroDivisionError(f'denominator divisible by {self.p}')
        return nmod(int(q.p), self.p) / nmod(d, self.p)

    def isz(self, a):            # zero in the ring (mod p: residue 0)
        return int(a) == 0

    def nz(self, a):             # certainly nonzero as the reduction of a rational number
        return int(a) != 0

    def eq(self, a, b):
        return a == b

    def inv(self, a):
        if int(a) == 0:
            raise ZeroDivisionError('residue 0 inverted')
        return self.one / a

    def mat(self, rows, ncols=None):
        if not rows:
            return nmod_mat(0, ncols or 0, self.p)
        if ncols is None:
            ncols = len(rows[0])
        if ncols == 0:
            return nmod_mat(len(rows), 0, self.p)
        return nmod_mat([[int(t) for t in r] for r in rows], self.p)

    def lists(self, M):
        return [[M[i, j] for j in range(M.ncols())] for i in range(M.nrows())]

    def minv(self, rows):
        M = self.mat(rows)
        return self.lists(M.inv())        # raises ZeroDivisionError if singular

    def mmul(self, a, b, ncols=None):
        if not a:
            return []
        if not b:
            return [[self.zero] * (ncols or 0) for _ in a]
        return self.lists(self.mat(a, len(b)) * self.mat(b, ncols))


class Ball:
    kind = 'ball'

    def __init__(self, bits):
        ctx.prec = bits
        self.bits = bits
        self.zero, self.one = arb(0), arb(1)
        self.name = f'arb {bits}'

    def __call__(self, q):
        if isinstance(q, arb):
            return q
        q = Q(q)
        return arb(q)

    def isz(self, a):            # exact zero ball
        return a.is_zero()

    def nz(self, a):
        return not a.contains(0)

    def eq(self, a, b):
        return (a - b).contains(0)

    def inv(self, a):
        if a.contains(0):
            raise ZeroDivisionError('ball containing 0 inverted')
        return 1 / a

    def mat(self, rows, ncols=None):
        if not rows:
            return arb_mat(0, ncols or 0)
        if ncols is None:
            ncols = len(rows[0])
        if ncols == 0:
            return arb_mat(len(rows), 0)
        return arb_mat(rows)

    def lists(self, M):
        return [[M[i, j] for j in range(M.ncols())] for i in range(M.nrows())]

    def minv(self, rows):
        W = self.mat(rows).inv()
        out = self.lists(W)
        assert all(t.is_finite() for r in out for t in r), 'ball inverse failed'
        return out

    def mmul(self, a, b, ncols=None):
        if not a:
            return []
        if not b:
            return [[self.zero] * (ncols or 0) for _ in a]
        return self.lists(self.mat(a, len(b)) * self.mat(b, ncols))


def pivots(R, rows):
    """Pivot columns of the reduced row echelon form of `rows` in the ring R (a ModP)."""
    if not rows or not rows[0]:
        return []
    M, rk = R.mat(rows).rref()
    out = []
    col = 0
    for i in range(rk):
        while int(M[i, col]) == 0:
            col += 1
        out.append(col)
        col += 1
    return out
