"""Generic version of the one-end game modulo a large prime P (see NOTES.md, Section 1).

A move (x, H, L): new node x (distinct from all earlier nodes), and a random hyperplane K of U[H]
that contains W_x(H) + U[L-1]; then K is extended greedily (randomly) to the highest order h
for which an extension exists (maximal stage), and U[j] <- U[j] cap K_j for j <= h.
The order of the stage is h (h = k means order >= k).
"""
import numpy as np

P = 268435399  # largest prime below 2^28: products and sums of up to 32 products fit in int64


def rref(M):
    """RREF modulo P of an integer matrix (rows); returns matrix of nonzero rows."""
    M = np.array(M, dtype=np.int64) % P
    if M.size == 0:
        return M.reshape(0, M.shape[1] if M.ndim == 2 else 0)
    nr, nc = M.shape
    r = 0
    for c in range(nc):
        if r == nr:
            break
        nz = np.nonzero(M[r:, c])[0]
        if nz.size == 0:
            continue
        i = r + nz[0]
        if i != r:
            M[[r, i]] = M[[i, r]]
        iv = pow(int(M[r, c]), P - 2, P)
        M[r] = (M[r] * iv) % P
        col = M[:, c].copy()
        col[r] = 0
        nzr = np.nonzero(col)[0]
        if nzr.size:
            M[nzr] = (M[nzr] - (col[nzr, None] * M[r][None, :]) % P) % P
        r += 1
    return M[:r]


def stack(*mats):
    mats = [m for m in mats if m is not None and m.shape[0] > 0]
    if not mats:
        return None
    return np.vstack(mats)


def rank(M):
    return 0 if M is None else rref(M).shape[0]


class Game:
    def __init__(self, k, seed=0):
        self.k = k
        self.rng = np.random.default_rng(seed)
        n = k + 1
        self.U = [np.eye(n, dtype=np.int64)[: j + 1] for j in range(k + 1)]
        self.invs = np.array([0] + [pow(i, P - 2, P) for i in range(1, n + 1)], dtype=np.int64)
        self.nodes = []
        self.orders = []  # order of each stage (k means >= k)

    def copy(self):
        g = Game.__new__(Game)
        g.k, g.rng, g.invs = self.k, self.rng, self.invs
        g.U = [u.copy() for u in self.U]
        g.nodes = list(self.nodes)
        g.orders = list(self.orders)
        return g

    def W(self, H, x):
        if H == 0 or self.U[H - 1].shape[0] == 0:
            return None
        B = self.U[H - 1]
        n = self.k + 1
        JB = np.zeros_like(B)
        JB[:, 1:] = (B[:, :-1] * self.invs[1:n][None, :]) % P
        TB = np.zeros_like(B)
        TB[:, 1:] = B[:, :-1]
        TB = (TB - (x * B) % P) % P
        return np.vstack([JB, TB])

    def rand_ann(self, S, H, notin):
        """random nu (length k+1, zero beyond H) with nu.S = 0 and nu.notin != 0, or None."""
        n = self.k + 1
        if S is None:
            N = np.eye(H + 1, dtype=np.int64)
        else:
            R = rref(S[:, : H + 1])
            piv = [int(np.nonzero(r)[0][0]) for r in R]
            free = [c for c in range(H + 1) if c not in piv]
            if not free:
                return None
            N = np.zeros((len(free), H + 1), dtype=np.int64)
            for a, f in enumerate(free):
                N[a, f] = 1
                for r, pc in zip(R, piv):
                    N[a, pc] = (-r[f]) % P
        coef = self.rng.integers(1, P, size=N.shape[0])
        nu = np.zeros(n, dtype=np.int64)
        nu[: H + 1] = ((coef[:, None] * N) % P).sum(axis=0) % P
        if not np.any((notin @ nu) % P):
            return None
        return nu

    def try_move(self, x, H, L):
        """Return (new U list, top order) or None."""
        U = self.U
        if U[H].shape[0] == 0:
            return None
        S = stack(self.W(H, x), U[L - 1] if L >= 1 else None)
        nu = self.rand_ann(S, H, U[H])
        if nu is None:
            return None
        K = cut(U[H], nu)
        nus = {H: nu}
        h = H
        while h < self.k:
            W1 = self.W(h + 1, x)
            S1 = stack(W1, K)
            # extendable iff U[h] not inside W1 + K
            if rank(stack(S1, U[h])) == rank(S1):
                break
            nu1 = self.rand_ann(S1, h + 1, U[h])
            if nu1 is None:
                break
            h += 1
            K = cut(U[h], nu1)
            nus[h] = nu1
        newU = list(U)
        # levels j <= H use nu; levels H < j <= h use nus[j]
        for j in range(h + 1):
            v = nus[j] if j in nus else nu
            newU[j] = cut(U[j], v)
        return newU, h

    def apply(self, x, newU, h):
        self.U = newU
        self.nodes.append(x)
        self.orders.append(h)

    def dims(self):
        return [u.shape[0] for u in self.U]

    def d(self):
        """d_j = number of stages of order < j, j = 0..k"""
        return [sum(1 for o in self.orders if o < j) for j in range(self.k + 1)]


def cut(B, nu):
    if B.shape[0] == 0:
        return B
    vals = ((B * nu[None, :]) % P).sum(axis=1) % P
    nz = np.nonzero(vals)[0]
    if nz.size == 0:
        return B
    i = nz[0]
    iv = pow(int(vals[i]), P - 2, P)
    rows = []
    for a in range(B.shape[0]):
        if a == i:
            continue
        if vals[a]:
            f = (int(vals[a]) * iv) % P
            rows.append((B[a] - (f * B[i]) % P) % P)
        else:
            rows.append(B[a])
    if not rows:
        return B[:0]
    return rref(np.array(rows))


def det_mod(M):
    M = np.array(M, dtype=np.int64) % P
    n = M.shape[0]
    det = 1
    for c in range(n):
        nz = np.nonzero(M[c:, c])[0]
        if nz.size == 0:
            return 0
        i = c + nz[0]
        if i != c:
            M[[c, i]] = M[[i, c]]
            det = (-det) % P
        det = det * int(M[c, c]) % P
        iv = pow(int(M[c, c]), P - 2, P)
        f = (M[c + 1:, c] * iv) % P
        M[c + 1:] = (M[c + 1:] - (f[:, None] * M[c][None, :]) % P) % P
    return det


def interp(xs, ys):
    """coefficients (low to high) of the polynomial through (xs, ys) mod P"""
    n = len(xs)
    coef = [0] * n
    for i in range(n):
        num = [1]
        den = 1
        for j in range(n):
            if j == i:
                continue
            num = [((num[a - 1] if a > 0 else 0) - xs[j] * (num[a] if a < len(num) else 0)) % P for a in range(len(num) + 1)]
            den = den * (xs[i] - xs[j]) % P
        f = ys[i] * pow(den, P - 2, P) % P
        for a in range(n):
            coef[a] = (coef[a] + f * num[a]) % P
    return coef


def roots_mod(coef):
    """roots in F_P of the polynomial with coefficients coef (low to high)"""
    from sympy.polys.galoistools import gf_from_int_poly, gf_factor_sqf, gf_strip
    from sympy.polys.domains import ZZ
    f = gf_strip([c % P for c in coef[::-1]])
    if len(f) <= 1:
        return []
    _, facs = gf_factor_sqf(f, P, ZZ)
    return sorted({int((-g[1]) * pow(int(g[0]), P - 2, P) % P) for g in facs if len(g) == 2})


def special_nodes(game, H, rng):
    """nodes x for which dim W_x(H) is smaller than for generic x, when generically W_x(H) = U[H]."""
    U = game.U
    if H == 0 or U[H - 1].shape[0] == 0 or U[H].shape[0] == 0:
        return []
    B = U[H]
    piv = [int(np.nonzero(r)[0][0]) for r in B]
    uH = B.shape[0]
    W0 = game.W(H, 0)            # rows: J u, t u
    nU = U[H - 1].shape[0]
    A1 = np.zeros_like(W0)
    A1[nU:] = U[H - 1]           # x-part: -x u in the second block
    C0 = W0[:, piv] % P
    C1 = A1[:, piv] % P
    xr = int(rng.integers(1, P))
    if rank((C0 - (xr * C1) % P) % P) < uH:
        return []                # a generic move exists already
    Lm = rng.integers(0, P, size=(uH, C0.shape[0])).astype(np.int64)

    def mat(x):
        M = (C0 - (x * C1) % P) % P
        out = np.zeros((uH, uH), dtype=np.int64)
        for i in range(C0.shape[0]):
            out = (out + (Lm[:, i:i + 1] * M[i:i + 1, :]) % P) % P
        return out
    xs = list(range(1, uH + 2))
    ys = [det_mod(mat(x)) for x in xs]
    cand = roots_mod(interp(xs, ys))
    return [x for x in cand if x not in game.nodes and rank((C0 - (x * C1) % P) % P) < uH]
