"""Checker a: exact linear algebra (Fractions) and rank modulo a prime."""
from fractions import Fraction


def rref(M, ncols):
    """Row-reduce a list of rows (lists of Fractions) in place; returns (rows, pivot columns)."""
    R = [list(r) for r in M]
    piv = []
    r = 0
    for c in range(ncols):
        p = None
        for i in range(r, len(R)):
            if R[i][c] != 0:
                p = i
                break
        if p is None:
            continue
        R[r], R[p] = R[p], R[r]
        inv = 1 / R[r][c]
        R[r] = [x * inv for x in R[r]]
        for i in range(len(R)):
            if i != r and R[i][c] != 0:
                f = R[i][c]
                R[i] = [a - f * b for a, b in zip(R[i], R[r])]
        piv.append(c)
        r += 1
        if r == len(R):
            break
    return R[:r], piv


def rank_Q(M, ncols):
    return len(rref(M, ncols)[1])


def solve_affine(M, rhs, ncols):
    """All solutions of M x = rhs: returns (x_particular, nullspace basis list) or None if inconsistent."""
    aug = [list(row) + [b] for row, b in zip(M, rhs)]
    R, piv = rref(aug, ncols + 1)
    if ncols in piv:
        return None
    xp = [Fraction(0)] * ncols
    for row, c in zip(R, piv):
        xp[c] = row[ncols]
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for f in free:
        v = [Fraction(0)] * ncols
        v[f] = Fraction(1)
        for row, c in zip(R, piv):
            v[c] = -row[f]
        basis.append(v)
    return xp, basis


def rank_mod_p(M, ncols, p=2147483647):
    """Rank modulo the prime p of a matrix with Fraction entries (denominators must be invertible mod p)."""
    R = []
    for row in M:
        rr = []
        for x in row:
            x = Fraction(x)
            assert x.denominator % p != 0
            rr.append(x.numerator * pow(x.denominator, -1, p) % p)
        R.append(rr)
    rank = 0
    nrows = len(R)
    for c in range(ncols):
        piv = None
        for i in range(rank, nrows):
            if R[i][c] % p:
                piv = i
                break
        if piv is None:
            continue
        R[rank], R[piv] = R[piv], R[rank]
        inv = pow(R[rank][c], -1, p)
        R[rank] = [x * inv % p for x in R[rank]]
        for i in range(rank + 1, nrows):
            f = R[i][c]
            if f:
                R[i] = [(a - f * b) % p for a, b in zip(R[i], R[rank])]
        rank += 1
        if rank == nrows:
            break
    return rank
