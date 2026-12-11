"""Exact stage-by-stage model of a system (A, C diagonal, eta) for linear problems, with repeated nodes,
modulo a prime P (see NOTES.md, Section 1). Generic (random) choices within prescribed patterns.

Stage s carries: node c_s, order h_s (capped at k), functional nu_s on P_{h_s} (moments nu_s[i] = nu_s(t^i)),
and the row r_s (entries at stages 1..s, r_s[s] = 1), which is the new row of R_{h_s}.
R_j = span{r_s : h_s >= j};  M_j = span{nu_s|P_j : h_s >= j};  U_j = annihilator of M_j in P_j.
A new stage with node y and functional nu of order H needs (Lemma 1 of quadratic/lower):
  sigma in R_{H-1}, functional nu o (t-y), sigma = 0 at the stages with node y;
  alpha in R_{H-1}, functional nu o J (only existence).
Its row is r_i = sigma_i/(c_i - y) (c_i != y), r_i = 0 (c_i = y), r_new = 1.
"""
import numpy as np

P = 268435399


def inv(a):
    return pow(int(a) % P, P - 2, P)


def rref(M):
    M = np.array(M, dtype=np.int64) % P
    nr, nc = M.shape
    r = 0
    piv = []
    for c in range(nc):
        if r == nr:
            break
        nz = np.nonzero(M[r:, c])[0]
        if nz.size == 0:
            continue
        i = r + nz[0]
        if i != r:
            M[[r, i]] = M[[i, r]]
        M[r] = (M[r] * inv(M[r, c])) % P
        col = M[:, c].copy()
        col[r] = 0
        nzr = np.nonzero(col)[0]
        if nzr.size:
            M[nzr] = (M[nzr] - (col[nzr, None] * M[r][None, :]) % P) % P
        piv.append(c)
        r += 1
    return M[:r], piv


def nullspace(M, ncols):
    if M.shape[0] == 0:
        return np.eye(ncols, dtype=np.int64)
    R, piv = rref(M)
    free = [c for c in range(ncols) if c not in set(piv)]
    N = np.zeros((len(free), ncols), dtype=np.int64)
    for a, f in enumerate(free):
        N[a, f] = 1
        for row, pc in zip(R, piv):
            N[a, pc] = (-row[f]) % P
    return N


def dotm(A, v):
    """(A @ v) mod P without overflow (entries < 2^28, chunks of 32)."""
    out = np.zeros(A.shape[0], dtype=np.int64)
    for i in range(0, A.shape[1], 32):
        out = (out + ((A[:, i:i + 32] * v[None, i:i + 32]) % P).sum(axis=1)) % P
    return out


def randcomb(N, rng):
    coef = rng.integers(1, P, size=N.shape[0]).astype(np.int64)
    out = np.zeros(N.shape[1], dtype=np.int64)
    for i in range(0, N.shape[0], 32):
        out = (out + ((coef[i:i + 32, None] * N[i:i + 32]) % P).sum(axis=0)) % P
    return out


class System:
    def __init__(self, k, rng):
        self.k = k
        self.rng = rng
        self.c = []          # nodes
        self.h = []          # orders
        self.NU = np.zeros((0, k + 1), dtype=np.int64)   # functionals (padded)
        self.R = np.zeros((0, 0), dtype=np.int64)        # rows (lower triangular)
        self.invs = [0] + [inv(i) for i in range(1, k + 3)]
        self._U = None

    def copy(self):
        s = System.__new__(System)
        s.k, s.rng, s.invs = self.k, self.rng, self.invs
        s.c, s.h = list(self.c), list(self.h)
        s.NU, s.R = self.NU.copy(), self.R.copy()
        s._U = self._U
        return s

    def M(self, j):
        idx = [s for s, hs in enumerate(self.h) if hs >= j]
        return self.NU[idx, : j + 1], idx

    def U(self):
        """list of bases (rows) of U_j, j = 0..k"""
        if self._U is None:
            out = []
            for j in range(self.k + 1):
                Mj, _ = self.M(j)
                out.append(nullspace(Mj, j + 1) if Mj.shape[0] else np.eye(j + 1, dtype=np.int64))
            self._U = out
        return self._U

    def dims(self):
        return tuple(u.shape[0] for u in self.U())

    def propose(self, y, H, L):
        """Random stage with node y, order >= H, functional with nu|P_{L-1} in M_{L-1}.
        Returns (nu (len H+1), sigma (len m)) or None if not useful at level H."""
        k = self.k
        m = len(self.c)
        idxH = [s for s, hs in enumerate(self.h) if hs >= H - 1] if H >= 1 else []
        idxL = [s for s, hs in enumerate(self.h) if hs >= L - 1] if L >= 1 else []
        Sy = [s for s in range(m) if self.c[s] == y]
        nb, ng, nd = len(idxH), len(idxH), len(idxL)
        nvar = H + 1 + nb + ng + nd
        rows = []
        ob, og, od = H + 1, H + 1 + nb, H + 1 + nb + ng
        for i in range(H):
            # sum beta_s nu_s[i] - (nu[i+1] - y nu[i]) = 0
            r = np.zeros(nvar, dtype=np.int64)
            r[i + 1] = P - 1
            r[i] = y % P
            for a, s in enumerate(idxH):
                r[ob + a] = self.NU[s, i]
            rows.append(r)
            # sum gamma_s nu_s[i] - nu[i+1]/(i+1) = 0
            r = np.zeros(nvar, dtype=np.int64)
            r[i + 1] = (P - self.invs[i + 1]) % P
            for a, s in enumerate(idxH):
                r[og + a] = self.NU[s, i]
            rows.append(r)
        for sp in Sy:
            r = np.zeros(nvar, dtype=np.int64)
            for a, s in enumerate(idxH):
                r[ob + a] = self.R[s, sp]
            rows.append(r)
        for i in range(L):
            r = np.zeros(nvar, dtype=np.int64)
            r[i] = P - 1
            for a, s in enumerate(idxL):
                r[od + a] = self.NU[s, i]
            rows.append(r)
        Mx = np.array(rows, dtype=np.int64).reshape(len(rows), nvar)
        N = nullspace(Mx, nvar)
        if N.shape[0] == 0:
            return None
        sol = randcomb(N, self.rng)
        nu = sol[: H + 1]
        UH = self.U()[H]
        if not np.any(dotm(UH, nu)):
            return None
        beta = sol[ob: ob + nb]
        sigma = np.zeros(m, dtype=np.int64)
        for a, s in enumerate(idxH):
            if beta[a]:
                sigma = (sigma + (int(beta[a]) * self.R[s, :m]) % P) % P
        return nu, sigma, beta, idxH

    def add(self, y, H, nu, sigma, beta, idxH):
        """Add the stage; compute its true order by extension; returns the order."""
        k = self.k
        m = len(self.c)
        # order of sigma: min h_s over its support (rows r_s are independent)
        sup = [s for a, s in enumerate(idxH) if beta[a]]
        hsig = min([self.h[s] for s in sup], default=k)
        # sigma's functional on P_{min(hsig,k)}: sum beta_s nu_s
        sf = np.zeros(k + 1, dtype=np.int64)
        for a, s in enumerate(idxH):
            if beta[a]:
                sf = (sf + (int(beta[a]) * self.NU[s]) % P) % P
        nuf = np.zeros(k + 1, dtype=np.int64)
        nuf[: H + 1] = nu
        h = H
        while h < k and hsig >= h:
            # candidate functional on P_{h+1}: nu'(t^{i+1}) = sf(t^i) + y nu'(t^i)
            nxt = nuf.copy()
            nxt[h + 1] = (sf[h] + y * nuf[h]) % P
            # alpha: nu' o J restricted to P_h must be in M_h
            Mh, _ = self.M(h)
            v = np.array([(nxt[i + 1] * self.invs[i + 1]) % P for i in range(h + 1)], dtype=np.int64)
            if Mh.shape[0]:
                r0 = rref(Mh)[0].shape[0]
                r1 = rref(np.vstack([Mh, v[None, :]]))[0].shape[0]
                ok = r1 == r0
            else:
                ok = not np.any(v)
            if not ok:
                break
            nuf = nxt
            h += 1
        row = np.zeros(m + 1, dtype=np.int64)
        for i in range(m):
            if self.c[i] != y:
                row[i] = (sigma[i] * inv((self.c[i] - y) % P)) % P
        row[m] = 1
        R = np.zeros((m + 1, m + 1), dtype=np.int64)
        R[:m, :m] = self.R
        R[m] = row
        self.R = R
        self.NU = np.vstack([self.NU, nuf[None, :]])
        self.c.append(y)
        self.h.append(h)
        self._U = None
        return h

    def d(self):
        return [sum(1 for o in self.h if o < j) for j in range(self.k + 1)]


def propose_pair(S, xi, H1, L1, H2, L2):
    """Two new stages A, B with the same fresh node xi: A of order H1, B of order H2 <= H1+1, with
    nu_B o J = nu_A + (old rows) on P_{H2-1}; generic otherwise. Returns ((nu1, sigma1, beta1, idx1),
    (nu2 (len H2+1), beta2 over old rows)) or None."""
    k = S.k
    m = len(S.c)
    assert xi not in S.c and H2 <= H1 + 1 and H2 >= 1
    i1 = [s for s, hs in enumerate(S.h) if hs >= H1 - 1] if H1 >= 1 else []
    i2 = [s for s, hs in enumerate(S.h) if hs >= H2 - 1]
    iL1 = [s for s, hs in enumerate(S.h) if hs >= L1 - 1] if L1 >= 1 else []
    iL2 = [s for s, hs in enumerate(S.h) if hs >= L2 - 1] if L2 >= 1 else []
    sizes = [H1 + 1, H2 + 1, len(i1), len(i1), len(i2), len(i2), len(iL1), len(iL2)]
    off = np.cumsum([0] + sizes)
    o_n1, o_n2, o_b1, o_g1, o_b2, o_g2, o_d1, o_d2 = off[:8]
    nvar = int(off[8])
    rows = []

    def row():
        return np.zeros(nvar, dtype=np.int64)
    for i in range(H1):  # stage A
        r = row(); r[o_n1 + i + 1] = P - 1; r[o_n1 + i] = xi % P
        for a, s in enumerate(i1):
            r[o_b1 + a] = S.NU[s, i]
        rows.append(r)
        r = row(); r[o_n1 + i + 1] = (P - S.invs[i + 1]) % P
        for a, s in enumerate(i1):
            r[o_g1 + a] = S.NU[s, i]
        rows.append(r)
    for i in range(H2):  # stage B
        r = row(); r[o_n2 + i + 1] = P - 1; r[o_n2 + i] = xi % P
        for a, s in enumerate(i2):
            r[o_b2 + a] = S.NU[s, i]
        rows.append(r)
        r = row(); r[o_n2 + i + 1] = (P - S.invs[i + 1]) % P
        r[o_n1 + i] = 1
        for a, s in enumerate(i2):
            r[o_g2 + a] = S.NU[s, i]
        rows.append(r)
    for i in range(L1):
        r = row(); r[o_n1 + i] = P - 1
        for a, s in enumerate(iL1):
            r[o_d1 + a] = S.NU[s, i]
        rows.append(r)
    for i in range(L2):
        r = row(); r[o_n2 + i] = P - 1
        if i <= H1:
            r[o_n1 + i] = 1 if False else 0
        for a, s in enumerate(iL2):
            r[o_d2 + a] = S.NU[s, i]
        rows.append(r)
    N = nullspace(np.array(rows, dtype=np.int64).reshape(len(rows), nvar), nvar)
    if N.shape[0] == 0:
        return None
    sol = randcomb(N, S.rng)
    nu1 = sol[o_n1:o_n1 + H1 + 1]
    nu2 = sol[o_n2:o_n2 + H2 + 1]
    if not np.any(dotm(S.U()[H1], nu1)):
        return None
    b1 = sol[o_b1:o_b1 + len(i1)]
    b2 = sol[o_b2:o_b2 + len(i2)]
    sig1 = np.zeros(m, dtype=np.int64)
    for a, s in enumerate(i1):
        if b1[a]:
            sig1 = (sig1 + (int(b1[a]) * S.R[s, :m]) % P) % P
    return (nu1, sig1, b1, i1), (nu2, b2, i2)


def apply_pair(S, xi, H1, H2, pr):
    """Apply a pair proposal to a copy of S; returns (new system, (h1, h2)) or None if B is useless."""
    (nu1, sig1, b1, i1), (nu2, b2, i2) = pr
    T = S.copy()
    h1 = T.add(xi, H1, nu1, sig1, b1, i1)
    m = len(T.c)
    if not np.any(dotm(T.U()[H2], nu2)):
        return None
    sig2 = np.zeros(m, dtype=np.int64)
    for a, s in enumerate(i2):
        if b2[a]:
            sig2 = (sig2 + (int(b2[a]) * T.R[s, :m]) % P) % P
    h2 = T.add(xi, H2, nu2, sig2, b2, i2)
    return T, (h1, h2)
