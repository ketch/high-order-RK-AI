"""Linear algebra over GF(p) (numpy int64) or over Q (numpy object arrays of Fractions). Check B of block_count.

Written for this check; no code of the author is used.  A "field" is an instance of Fp(p) or Qf().
All matrices are 2-d numpy arrays; rows are vectors.
"""
from fractions import Fraction
import numpy as np


class Fp:
    def __init__(self, p):
        self.p = int(p)
        self.dtype = np.int64

    def name(self):
        return f"GF({self.p})"

    def conv(self, x):
        """Convert an int, a Fraction or a string 'a/b' to a residue."""
        f = Fraction(x)
        den = f.denominator % self.p
        if den == 0:
            raise ZeroDivisionError("denominator divisible by p")
        return f.numerator % self.p * pow(den, self.p - 2, self.p) % self.p

    def arr(self, rows):
        return np.array([[self.conv(x) for x in r] for r in rows], dtype=np.int64).reshape(len(rows), -1)

    def vec(self, xs):
        return np.array([self.conv(x) for x in xs], dtype=np.int64)

    def zeros(self, shape):
        return np.zeros(shape, dtype=np.int64)

    def eye(self, n):
        return np.eye(n, dtype=np.int64)

    def inv(self, a):
        a = int(a) % self.p
        if a == 0:
            raise ZeroDivisionError
        return pow(a, self.p - 2, self.p)

    def red(self, M):
        return M % self.p

    def matmul(self, X, Y):
        # entries < p < 2^31; split Y into 11-bit limbs so that every integer sum stays below 2^62 (inner dim < 2^20)
        p = self.p
        X = np.asarray(X, dtype=np.int64) % p
        Y = np.asarray(Y, dtype=np.int64) % p
        if X.shape[1] >= (1 << 20) or p >= (1 << 31):
            raise ValueError("matmul limits")
        out = np.zeros((X.shape[0], Y.shape[1]), dtype=np.int64)
        for sh in (22, 11, 0):
            limb = (Y >> sh) & 2047
            part = (X @ limb) % p
            out = (out + part * ((1 << sh) % p)) % p
        return out

    def mul_scalar_rows(self, M, s):
        return (M * (int(s) % self.p)) % self.p

    def iszero(self, M):
        return not np.any(M % self.p)

    def rref(self, M):
        """Reduced row echelon form. Returns (R, pivots) with R having len(pivots) nonzero rows first."""
        p = self.p
        R = np.array(M, dtype=np.int64) % p
        nr, nc = R.shape
        piv = []
        r = 0
        for c in range(nc):
            if r == nr:
                break
            nz = np.nonzero(R[r:, c])[0]
            if len(nz) == 0:
                continue
            i = r + nz[0]
            if i != r:
                R[[r, i]] = R[[i, r]]
            R[r] = (R[r] * pow(int(R[r, c]), p - 2, p)) % p
            col = R[:, c].copy()
            col[r] = 0
            rows = np.nonzero(col)[0]
            if len(rows):
                R[rows] = (R[rows] - (col[rows, None] * R[r][None, :]) % p) % p
            piv.append(c)
            r += 1
        return R, piv


class Qf:
    def __init__(self):
        self.dtype = object

    def name(self):
        return "Q"

    def conv(self, x):
        return Fraction(x)

    def arr(self, rows):
        return np.array([[Fraction(x) for x in r] for r in rows], dtype=object).reshape(len(rows), -1)

    def vec(self, xs):
        return np.array([Fraction(x) for x in xs], dtype=object)

    def zeros(self, shape):
        Z = np.empty(shape, dtype=object)
        Z.fill(Fraction(0))
        return Z

    def eye(self, n):
        Z = self.zeros((n, n))
        for i in range(n):
            Z[i, i] = Fraction(1)
        return Z

    def inv(self, a):
        return 1 / Fraction(a)

    def red(self, M):
        return M

    def matmul(self, X, Y):
        return X.dot(Y)

    def mul_scalar_rows(self, M, s):
        return M * Fraction(s)

    def iszero(self, M):
        return all(x == 0 for x in np.asarray(M).ravel())

    def rref(self, M):
        R = np.array(M, dtype=object).copy()
        nr, nc = R.shape
        piv = []
        r = 0
        for c in range(nc):
            if r == nr:
                break
            nz = [i for i in range(r, nr) if R[i, c] != 0]
            if not nz:
                continue
            i = nz[0]
            if i != r:
                R[[r, i]] = R[[i, r]]
            R[r] = R[r] / R[r, c]
            for i2 in range(nr):
                if i2 != r and R[i2, c] != 0:
                    R[i2] = R[i2] - R[i2, c] * R[r]
            piv.append(c)
            r += 1
        return R, piv


def rank(F, M):
    if M.shape[0] == 0 or M.shape[1] == 0:
        return 0
    return len(F.rref(M)[1])


def basis(F, M):
    """Row basis (rref rows) of the row space of M."""
    if M.shape[0] == 0:
        return M
    R, piv = F.rref(M)
    return R[:len(piv)]


def solve_rows(F, M, V):
    """X with X M = V (M: m x L with independent rows, V: r x L). Raises if some row of V is not in the span."""
    m = M.shape[0]
    r = V.shape[0]
    if r == 0:
        return F.zeros((0, m))
    Aug = np.concatenate([M.T, V.T], axis=1)
    R, piv = F.rref(Aug)
    if piv[:m] != list(range(m)):
        raise RuntimeError("solve_rows: rows of M dependent")
    if len(piv) > m:
        raise RuntimeError("solve_rows: vector not in span")
    return R[:m, m:].T.copy()


def left_kernel(F, M):
    """Basis of {x : x M = 0} (rows)."""
    n = M.shape[0]
    Aug = np.concatenate([M, F.eye(n)], axis=1)
    R, piv = F.rref(Aug)
    nc = M.shape[1]
    rows = [i for i in range(len(piv)) if piv[i] >= nc]
    # rows of R whose M-part is zero: pivots beyond nc; plus zero rows (none, since I part has full rank)
    K = R[rows, nc:] if rows else F.zeros((0, n))
    return K
