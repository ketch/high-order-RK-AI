"""Cut levels and stage orders of a one-end system (A, C, eta) modulo P, from the definitions only.

U_j(s) = polynomials of the elements of E_j that vanish at stages 0..s (valid for systems admissible at j;
../growth_measure/NOTES.md, Section 1, with the correction of check A), computed from an echelon form of the
pairs (column, polynomial) spanning E_j. The order h_s = largest j for which stage s is not a pivot of F_j
(F_j = columns of E_j with polynomial 0); capped at K.

Returns cut[s][j] (stage s lowers dim U_j) and h[s]; independent of the stored functionals NU of the game code.
"""
import json
from fractions import Fraction
import numpy as np
from linalg import P, rref, rank


def modp(q):
    f = Fraction(q)
    if f.denominator % P == 0:
        raise ZeroDivisionError("denominator divisible by P")
    return f.numerator % P * pow(f.denominator % P, P - 2, P) % P


def load(path):
    d = json.load(open(path))
    K = int(d['k'])
    if 'NU' in d:
        if int(d['P']) != P:
            raise ValueError('prime mismatch')
        A = np.array(d['A'], dtype=np.int64) % P
        c = np.array([int(x) % P for x in d['nodes']], dtype=np.int64)
        eta = np.array([int(x) % P for x in d['eta']], dtype=np.int64)
    else:
        if d.get('field', 'Q') != 'Q':
            raise ValueError('number field system, not handled')
        A = np.array([[modp(x) for x in row] for row in d['A']], dtype=np.int64)
        c = np.array([modp(x) for x in d['c']], dtype=np.int64)
        eta = np.array([modp(x) for x in d['eta']], dtype=np.int64)
    return d, K, A, c, eta


def Jp(p, L):
    out = np.zeros(L, dtype=np.int64)
    for i in range(L - 1):
        if p[i]:
            out[i + 1] = p[i] * pow(i + 1, P - 2, P) % P
    return out


def Tp(p, L):
    out = np.zeros(L, dtype=np.int64)
    out[1:] = p[:L - 1]
    return out


def matvec(A, v):
    return (A.astype(object).dot(v.astype(object)) % P).astype(np.int64)


def pair_bases(A, c, eta, K):
    """B[j] = basis (rows) of the pairs (w eta, w^) for |w| <= j, polynomial part in P_K coordinates."""
    n = len(eta)
    L = K + 1
    cur = np.zeros((1, n + L), dtype=np.int64)
    cur[0, :n] = eta % P
    cur[0, n] = 1
    R, piv, r = rref(cur)
    bases = [R[:r].copy()]
    for j in range(1, K + 1):
        new = [bases[-1]]
        for v in bases[-1]:
            col, pol = v[:n], v[n:]
            a = np.concatenate([matvec(A, col), Jp(pol, L)])
            t = np.concatenate([(c * col) % P, Tp(pol, L)])
            new.append(a[None, :])
            new.append(t[None, :])
        R, piv, r = rref(np.vstack(new))
        bases.append(R[:r].copy())
    return bases


def analyze_system(A, c, eta, K):
    n = len(eta)
    bases = pair_bases(A, c, eta, K)
    dims = []   # dims[j][m] = dim U_j after stages 0..m-1
    hcap = [-1] * n
    for j in range(K + 1):
        B = bases[j]
        # admissibility at j: poly parts span P_j, and no element with zero column and nonzero polynomial
        R, piv, r = rref(B)
        piv = list(piv[:r])
        if any(p >= n for p in piv):
            raise RuntimeError(f"level {j}: element with zero column and nonzero polynomial (not admissible)")
        if rank(B[:, n:n + j + 1].copy()) != j + 1:
            raise RuntimeError(f"level {j}: polynomials do not span P_{j}")
        # U_j(m): poly parts of rows with pivot >= m
        order = sorted(range(r), key=lambda i: -piv[i])
        dm = [0] * (n + 1)
        acc = np.zeros((0, j + 1), dtype=np.int64)
        rk = 0
        idx = 0
        for m in range(n, -1, -1):
            while idx < r and piv[order[idx]] >= m:
                acc = np.vstack([acc, R[order[idx], n:n + j + 1][None, :]])
                idx += 1
            if acc.shape[0]:
                rk = rank(acc.copy())
            dm[m] = rk
        if dm[0] != j + 1:
            raise RuntimeError("U_j(0) != P_j")
        dims.append(dm)
        # F_j: rows of the echelon form with poly columns first
        Bp = np.hstack([B[:, n:], B[:, :n]])
        R2, piv2, r2 = rref(Bp)
        Frows = [R2[i, L_:] for i, L_ in [(i, K + 1) for i in range(r2)] if piv2[i] >= K + 1]
        if Frows:
            F = np.array(Frows, dtype=np.int64)
            R3, piv3, r3 = rref(F)
            pivF = set(int(p) for p in piv3[:r3])
        else:
            pivF = set()
        for s in range(n):
            if s not in pivF:
                hcap[s] = j
    cut = [[dims[j][s] - dims[j][s + 1] if j < len(dims) else 0 for j in range(K + 1)] for s in range(n)]
    for s in range(n):
        for j in range(K + 1):
            if cut[s][j] not in (0, 1):
                raise RuntimeError("drop > 1")
    final = [dims[j][n] for j in range(K + 1)]
    return cut, hcap, final


if __name__ == '__main__':
    import sys
    d, K, A, c, eta = load(sys.argv[1])
    cut, h, final = analyze_system(A, c, eta, K)
    print("orders recomputed:", h)
    print("orders stored    :", d['orders'])
    print("final dims:", final)
