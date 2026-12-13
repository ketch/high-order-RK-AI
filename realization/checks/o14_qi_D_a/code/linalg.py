"""Small exact linear algebra over Q (Fractions)."""
from fractions import Fraction as Fr

def rref(M, ncols):
    """Return (R, pivots) for a list of rows (copies)."""
    R = [list(r) for r in M]
    piv = []; i = 0
    for j in range(ncols):
        k = next((k for k in range(i, len(R)) if R[k][j] != 0), None)
        if k is None: continue
        R[i], R[k] = R[k], R[i]
        inv = 1 / Fr(R[i][j]); R[i] = [x * inv for x in R[i]]
        for k2 in range(len(R)):
            if k2 != i and R[k2][j] != 0:
                c = R[k2][j]; R[k2] = [a - c * b for a, b in zip(R[k2], R[i])]
        piv.append(j); i += 1
        if i == len(R): break
    return R[:i], piv

def nullspace(M, ncols):
    """Basis of {v : M v = 0}; each basis vector has 1 at its own free coordinate, 0 at the other free ones."""
    R, piv = rref(M, ncols)
    free = [j for j in range(ncols) if j not in piv]
    basis = []
    for fj in free:
        v = [Fr(0)] * ncols; v[fj] = Fr(1)
        for row, pj in zip(R, piv):
            v[pj] = -row[fj]
        basis.append((fj, v))
    return basis

def matvec(M, v):
    return [sum(a * b for a, b in zip(r, v) if a != 0) for r in M]
