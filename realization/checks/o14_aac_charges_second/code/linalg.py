"""Exact linear algebra over a field whose elements are Fractions or NFElem (core.py)."""
from fractions import Fraction as Fr
from core import iszero, inv


def rref(A):
    A = [row[:] for row in A]
    nr = len(A)
    nc = len(A[0]) if nr else 0
    pivots = []
    r = 0
    for c in range(nc):
        piv = next((i for i in range(r, nr) if not iszero(A[i][c])), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        ip = inv(A[r][c])
        A[r] = [x * ip for x in A[r]]
        for i in range(nr):
            if i != r and not iszero(A[i][c]):
                fac = A[i][c]
                A[i] = [x - fac * y for x, y in zip(A[i], A[r])]
        pivots.append(c)
        r += 1
        if r == nr:
            break
    return A, pivots


def rank(A):
    return len(rref(A)[1])


def nullspace(A, zero, one):
    R, piv = rref(A)
    nc = len(A[0])
    free = [c for c in range(nc) if c not in piv]
    basis = []
    for fc in free:
        v = [zero] * nc
        v[fc] = one
        for i, pc in enumerate(piv):
            v[pc] = zero - R[i][fc]
        basis.append(v)
    return basis


def solve(A, b):
    """Solve square nonsingular A x = b exactly."""
    n = len(A)
    M = [list(A[i]) + [b[i]] for i in range(n)]
    R, piv = rref(M)
    if piv != list(range(n)):
        raise ZeroDivisionError("singular system")
    return [R[i][n] for i in range(n)]


def left_nullspace(A, zero, one):
    At = [list(col) for col in zip(*A)]
    return nullspace(At, zero, one)
