"""Exact one-end U-game over F_q with distinct nodes (growth_measure/NOTES.md, Section 1), numba core.

State: U_j (j = 0..k), subspaces of P_j (polynomials of degree <= j), stored as RREF bases of coefficient
vectors of length k+1 (coefficient of t^i at index i), in a padded array Ub[j, :u[j], :].
Move (node x, order H, functional nu on P_H): nu kills W_x(H) = J U_{H-1} + (t-x) U_{H-1} and not U_H;
then U_j <- U_j cap ker(nu|P_j) for j <= H.  The levels that drop form an interval [L, H].
Closure property of every state (asserted): U_{j-1} + t U_{j-1} + J U_{j-1} is contained in U_j.
Requires k + 1 < q (J divides by 1..k).
"""
import numpy as np
from numba import njit


@njit(cache=True)
def rref_mod(M, q):
    """RREF of M (int64, copied) modulo q; returns (R, r) with R[:r] the nonzero rows."""
    R = M.copy() % q
    nr, nc = R.shape
    r = 0
    for c in range(nc):
        if r == nr:
            break
        sel = -1
        for i in range(r, nr):
            if R[i, c] != 0:
                sel = i
                break
        if sel < 0:
            continue
        if sel != r:
            for j in range(nc):
                tmp = R[r, j]; R[r, j] = R[sel, j]; R[sel, j] = tmp
        iv = 1
        b = R[r, c]; e = q - 2
        while e > 0:
            if e & 1:
                iv = iv * b % q
            b = b * b % q
            e >>= 1
        for j in range(nc):
            R[r, j] = R[r, j] * iv % q
        for i in range(nr):
            if i != r and R[i, c] != 0:
                f = R[i, c]
                for j in range(nc):
                    R[i, j] = (R[i, j] - f * R[r, j]) % q
        r += 1
    return R, r


@njit(cache=True)
def rank_mod(M, q):
    return rref_mod(M, q)[1]


@njit(cache=True)
def wmat(Ub, u, H, x, k, q, invs):
    """rows J u_i and (t-x) u_i for the basis u_i of U_{H-1} (vectors of length k+1)."""
    n = u[H - 1]
    W = np.zeros((2 * n, k + 1), dtype=np.int64)
    for a in range(n):
        for i in range(k):
            v = Ub[H - 1, a, i]
            if v != 0:
                W[a, i + 1] = v * invs[i + 1] % q
                W[n + a, i + 1] = (W[n + a, i + 1] + v) % q
                W[n + a, i] = (W[n + a, i] - x * v) % q
    return W


@njit(cache=True)
def wdims(Ub, u, k, q, invs):
    """D[H, x] = dim W_x(H) for H = 1..k, x = 0..q-1 (D[0, :] = 0)."""
    D = np.zeros((k + 1, q), dtype=np.int64)
    for H in range(1, k + 1):
        if u[H - 1] == 0:
            continue
        for x in range(q):
            D[H, x] = rank_mod(wmat(Ub, u, H, x, k, q, invs), q)
    return D


@njit(cache=True)
def nullspace_mod(S, ncols, q):
    """basis (rows) of {v in F_q^ncols : S v = 0}."""
    if S.shape[0] == 0:
        N = np.zeros((ncols, ncols), dtype=np.int64)
        for i in range(ncols):
            N[i, i] = 1
        return N
    R, r = rref_mod(S, q)
    piv = np.full(ncols, -1, dtype=np.int64)
    isp = np.zeros(ncols, dtype=np.bool_)
    for i in range(r):
        for c in range(ncols):
            if R[i, c] != 0:
                piv[i] = c
                isp[c] = True
                break
    nf = ncols - r
    N = np.zeros((nf, ncols), dtype=np.int64)
    a = 0
    for f in range(ncols):
        if isp[f]:
            continue
        N[a, f] = 1
        for i in range(r):
            N[a, piv[i]] = (q - R[i, f]) % q
        a += 1
    return N


@njit(cache=True)
def cut_level(B, n, nu, q):
    """basis of span(B[:n]) cap ker(nu); returns (newB padded to B.shape, new n)."""
    out = np.zeros_like(B)
    vals = np.zeros(n, dtype=np.int64)
    idx = -1
    for a in range(n):
        s = 0
        for i in range(B.shape[1]):
            s = (s + B[a, i] * nu[i]) % q
        vals[a] = s
        if s != 0 and idx < 0:
            idx = a
    if idx < 0:
        out[:n] = B[:n]
        return out, n
    b = vals[idx]; e = q - 2; iv = 1
    while e > 0:
        if e & 1:
            iv = iv * b % q
        b = b * b % q
        e >>= 1
    tmp = np.zeros((n - 1, B.shape[1]), dtype=np.int64)
    m = 0
    for a in range(n):
        if a == idx:
            continue
        f = vals[a] * iv % q
        for i in range(B.shape[1]):
            tmp[m, i] = (B[a, i] - f * B[idx, i]) % q
        m += 1
    R, r = rref_mod(tmp, q)
    assert r == n - 1
    out[:r] = R[:r]
    return out, r


class State:
    def __init__(self, k, q):
        assert k + 1 < q
        self.k, self.q = k, q
        self.invs = np.array([0] + [pow(i, q - 2, q) for i in range(1, k + 2)], dtype=np.int64)
        self.Ub = np.zeros((k + 1, k + 1, k + 1), dtype=np.int64)
        for j in range(k + 1):
            for l in range(j + 1):
                self.Ub[j, l, l] = 1
        self.u = np.arange(1, k + 2, dtype=np.int64)
        self.used = []        # nodes used
        self.orders = []      # orders of the stages
        self._D = None

    def copy(self):
        s = State.__new__(State)
        s.k, s.q, s.invs = self.k, self.q, self.invs
        s.Ub, s.u = self.Ub.copy(), self.u.copy()
        s.used, s.orders = list(self.used), list(self.orders)
        s._D = self._D
        return s

    def D(self):
        if self._D is None:
            self._D = wdims(self.Ub, self.u, self.k, self.q, self.invs)
        return self._D

    def basis(self, j):
        return self.Ub[j, :self.u[j], :]

    def annihilator(self, H, x, L):
        """basis of functionals nu on P_H (padded to k+1) killing W_x(H) and U_{L-1} (L >= 1), or W only (L = 0)."""
        k, q = self.k, self.q
        rows = [wmat(self.Ub, self.u, H, x, k, q, self.invs)] if H >= 1 and self.u[H - 1] else []
        if L >= 1 and self.u[L - 1]:
            rows.append(self.basis(L - 1))
        S = np.vstack(rows)[:, :H + 1] if rows else np.zeros((0, H + 1), dtype=np.int64)
        N = nullspace_mod(S.astype(np.int64), H + 1, q)
        out = np.zeros((N.shape[0], k + 1), dtype=np.int64)
        out[:, :H + 1] = N
        return out

    def apply(self, x, H, nu):
        """cut levels 0..H by nu; returns L (lowest level that drops)."""
        k, q = self.k, self.q
        vals = (self.basis(H) @ nu) % q
        assert np.any(vals), "nu does not cut U_H"
        L = None
        for j in range(H + 1):
            B, n = cut_level(self.Ub[j], int(self.u[j]), nu, q)
            if n < self.u[j]:
                L = j if L is None else L
            else:
                assert L is None, "levels that drop must form an interval"
            self.Ub[j], self.u[j] = B, n
        self.used.append(x)
        self.orders.append(H)
        self._D = None
        return L

    def check_closure(self):
        """U_{j-1} + t U_{j-1} + J U_{j-1} inside U_j for all j (fail fast)."""
        k, q = self.k, self.q
        for j in range(1, k + 1):
            if self.u[j - 1] == 0:
                continue
            B = self.basis(j - 1)
            Wt = wmat(self.Ub, self.u, j, 0, k, q, self.invs)
            S = np.vstack([B, Wt])
            r0 = rank_mod(self.basis(j).copy(), q)
            r1 = rank_mod(np.vstack([self.basis(j), S]), q)
            assert r0 == r1 == self.u[j], "closure property violated"

    def d(self):
        return [sum(1 for o in self.orders if o < j) for j in range(self.k + 1)]
