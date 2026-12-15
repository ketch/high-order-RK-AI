"""Scalar rings for check A of cgpt/order100: F_p (python-flint nmod), Q (fmpq), real balls (arb).

All three receive the exact rational data of the construction by conv(); F_p and the balls are images of
the exact computation (see NOTES.md, Section 1):
 - F_p: if every division and matrix inversion of the computation succeeds modulo p, every exact
   intermediate quantity lies in Z_(p) and the computation modulo p is its image under Z_(p) -> F_p;
 - balls: each ball encloses the exact rational quantity (arb guarantees), as long as no division by a
   ball containing 0 occurs and every matrix inversion is certified.
"""
from flint import nmod, nmod_mat, fmpq, fmpq_mat, arb, arb_mat


class NotUnit(Exception):
    pass


class Fp:
    kind = "fp"

    def __init__(self, p):
        self.p = p
        self.stats = {"inverses": 0, "max_inverse": 0, "divisions": 0}

    def c(self, q):
        if not isinstance(q, fmpq):
            q = fmpq(q)
        d = int(q.denominator) % self.p
        if d == 0:
            raise NotUnit("denominator divisible by p")
        return nmod(int(q.numerator), self.p) / nmod(d, self.p)

    def inv(self, x):
        self.stats["divisions"] += 1
        if x == 0:
            raise NotUnit("division by zero modulo p")
        return 1 / x

    def reduces_to_zero(self, x):          # necessary condition for x = 0 over Q, not a proof
        return x == 0

    def proved_nonzero(self, x):            # proof that the rational number is nonzero (x is its reduction)
        return x != 0

    def eq(self, x, y):
        return x == y

    def ints(self, rows):
        return [[int(v) for v in r] for r in rows]

    def matinv(self, rows):
        n = len(rows)
        self.stats["inverses"] += 1
        self.stats["max_inverse"] = max(self.stats["max_inverse"], n)
        X = nmod_mat(self.ints(rows), self.p)
        if X.det() == 0:
            raise NotUnit("singular matrix modulo p")
        return X.inv().tolist()

    def matmul(self, X, Y):
        if not X or not Y or not Y[0]:
            return [[self.c(0)] * (len(Y[0]) if Y else 0) for _ in X]
        return (nmod_mat(self.ints(X), self.p) * nmod_mat(self.ints(Y), self.p)).tolist()


class QQ:
    kind = "qq"

    def __init__(self):
        self.stats = {"inverses": 0, "max_inverse": 0, "divisions": 0}

    def c(self, q):
        return q if isinstance(q, fmpq) else fmpq(q)

    def inv(self, x):
        self.stats["divisions"] += 1
        if x == 0:
            raise NotUnit("division by zero over Q")
        return 1 / x

    def reduces_to_zero(self, x):
        return x == 0

    def proved_nonzero(self, x):
        return x != 0

    def eq(self, x, y):
        return x == y

    def matinv(self, rows):
        self.stats["inverses"] += 1
        self.stats["max_inverse"] = max(self.stats["max_inverse"], len(rows))
        X = fmpq_mat(rows)
        if X.det() == 0:
            raise NotUnit("singular matrix over Q")
        return X.inv().tolist()

    def matmul(self, X, Y):
        if not X or not Y or not Y[0]:
            return [[fmpq(0)] * (len(Y[0]) if Y else 0) for _ in X]
        return (fmpq_mat(X) * fmpq_mat(Y)).tolist()


class Ball:
    kind = "ball"

    def __init__(self):
        self.stats = {"inverses": 0, "max_inverse": 0, "divisions": 0}

    def c(self, q):
        return arb(q if isinstance(q, fmpq) else fmpq(q))

    def inv(self, x):
        self.stats["divisions"] += 1
        if x.contains(0):
            raise NotUnit("division by a ball containing 0")
        return 1 / x

    def reduces_to_zero(self, x):           # here: proved to be exactly zero
        return x.is_zero()

    def proved_nonzero(self, x):
        return not x.contains(0)

    def eq(self, x, y):
        return (x - y).contains(0)

    def matinv(self, rows):
        self.stats["inverses"] += 1
        self.stats["max_inverse"] = max(self.stats["max_inverse"], len(rows))
        return arb_mat(rows).inv().tolist()     # raises unless the inverse is certified

    def matmul(self, X, Y):
        if not X or not Y or not Y[0]:
            return [[arb(0)] * (len(Y[0]) if Y else 0) for _ in X]
        return (arb_mat(X) * arb_mat(Y)).tolist()
