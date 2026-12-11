"""Delta(U) = {g in P_(j-1): g, Jg, tg in U} (NOTES.md, (F5)); used by sample.py and replay.py."""
import numpy as np


def delta_basis(B, j, q, invs):
    """Delta(U) = {g in P_(j-1): g, Jg and tg in U} for U = span(B) in P_j (rows of length >= j+1)."""
    from engine import nullspace_mod
    if j == 0:
        return np.zeros((0, 1), np.int64)
    Bj = np.asarray(B, np.int64)[:, :j + 1] if len(B) else np.zeros((0, j + 1), np.int64)
    Phi = nullspace_mod(Bj, j + 1, q)          # annihilator of U in P_j (functionals as vectors)
    rows = []
    for ph in Phi:
        rows.append([ph[i + 1] * invs[i + 1] % q for i in range(j)])
        rows.append([ph[i + 1] % q for i in range(j)])
        rows.append([ph[i] % q for i in range(j)])
    M = np.array(rows, np.int64).reshape(len(rows), j)
    return nullspace_mod(M, j, q)               # basis of Delta(U) in P_(j-1)


def dim_delta(S, j, times):
    B = S.basis(j)
    jj = j
    for _ in range(times):
        B = delta_basis(B, jj, S.q, S.invs)
        jj -= 1
        if jj < 0:
            return 0
    return B.shape[0]
