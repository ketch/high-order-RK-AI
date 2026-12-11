"""Exact row model of the one-end game modulo P, with repeated nodes and special moves.

See NOTES.md, Sections 0-1. A state is a list of stages (node c_s, order h_s <= k, functional nu_s given by
its moments nu_s(t^i), i = 0..k, and row r_s). Moves:
  chain(y, m, H): m stages with the same node y and orders H, ..., H+m-1, functionals psi o J^(m-i)
                  (m = 1 is a single stage; m >= 2 generalizes the opening of short_proofs.tex lem:opening);
  y may be fresh (random), an earlier node, or a special root (rank drop of the constraint matrix in y).
Every stage is checked by Lemma A when added (feasibility of sigma and alpha), and `verify` rebuilds
(A, C, eta) from the stored data and checks admissibility from the definition.
"""
import numpy as np
from linalg import P, inv, rref, rank, nullspace, matmul, matvec, solve, det, roots, interpolate, pgcd, pmod, _pdiv

INV = None
FACT = None


def _tables(k):
    global INV, FACT
    if INV is None or len(INV) < 2 * k + 10:
        n = 2 * k + 64
        INV = np.array([0] + [pow(i, P - 2, P) for i in range(1, n)], dtype=np.int64)
        FACT = [1] * n
        for i in range(1, n):
            FACT[i] = FACT[i - 1] * i % P


def Jpoly(u, L):
    """J u as a vector of length L (u has length <= L-1)."""
    out = np.zeros(L, dtype=np.int64)
    n = len(u)
    out[1:n + 1] = (u * INV[1:n + 1]) % P
    return out


def Tpoly(u, y, L):
    """(t - y) u as a vector of length L."""
    out = np.zeros(L, dtype=np.int64)
    n = len(u)
    out[1:n + 1] = u
    out[:n] = (out[:n] - (y % P) * u) % P
    return out


def compJ(psi, a, L):
    """moments of psi o J^a on P_(L-1): (psi o J^a)(t^j) = psi(t^(j+a)) j!/(j+a)!"""
    out = np.zeros(L, dtype=np.int64)
    for j in range(L):
        out[j] = psi[j + a] * FACT[j] % P * pow(FACT[j + a], P - 2, P) % P
    return out


class State:
    def __init__(self, k, rng):
        _tables(k)
        self.k = k
        self.rng = rng
        self.c = [0]
        self.h = [k]
        nu = np.zeros(k + 1, dtype=np.int64); nu[0] = 1
        self.NU = nu[None, :].copy()
        self.R = np.ones((1, 1), dtype=np.int64)
        self.A = np.zeros((1, 1), dtype=np.int64)
        self.eta = np.ones(1, dtype=np.int64)
        self._U = {}
        self._Uy = {}
        self.log = [("start",)]

    def copy(self):
        s = State.__new__(State)
        s.k, s.rng = self.k, self.rng
        s.c, s.h = list(self.c), list(self.h)
        s.NU, s.R, s.A, s.eta = self.NU, self.R, self.A, self.eta  # replaced (not mutated) on add
        s._U, s._Uy = dict(self._U), dict(self._Uy)
        s.log = list(self.log)
        return s

    @property
    def n(self):
        return len(self.c)

    # ---------- spaces ----------
    def idx(self, j):
        return np.array([s for s in range(self.n) if self.h[s] >= j], dtype=np.int64)

    def U(self, j):
        if j not in self._U:
            ix = self.idx(j)
            self._U[j] = nullspace(self.NU[ix, :j + 1].copy(), j + 1)
        return self._U[j]

    def Uy(self, y, j):
        """annihilator in P_j of the functionals of rows of order >= j vanishing at all stages with node y"""
        Sy = [s for s in range(self.n) if self.c[s] == y]
        if not Sy:
            return self.U(j)
        key = (y, j)
        if key not in self._Uy:
            ix = self.idx(j)
            G = self.R[np.ix_(ix, Sy)]
            B = nullspace(G.T.copy(), len(ix))          # beta with beta G = 0
            F = matmul(B, self.NU[ix, :j + 1].copy())
            self._Uy[key] = nullspace(F, j + 1)
        return self._Uy[key]

    def dims(self):
        return tuple(self.U(j).shape[0] for j in range(self.k + 1))

    def done(self):
        return self.U(self.k).shape[0] == 0

    def d(self):
        return [sum(1 for o in self.h if o < j) for j in range(self.k + 1)]

    # ---------- constraints ----------
    def chain_rows(self, y, m, H, fresh=False):
        """Constraint rows on psi in P_(H+m-1)^*: psi annihilates J^m U_(H-1) and J^(m-i)(t-y) U^(y)_(H+i-2)."""
        D = H + m - 1
        L = D + 1
        rows = []
        for u in self.U(H - 1):
            v = u
            for _ in range(m):
                v = Jpoly(v, len(v) + 1)
            rows.append(np.concatenate([v, np.zeros(L - len(v), dtype=np.int64)]))
        for i in range(1, m + 1):
            j = H + i - 2
            Ub = self.U(j) if fresh else self.Uy(y, j)
            for u in Ub:
                v = Tpoly(u, y, len(u) + 1)
                for _ in range(m - i):
                    v = Jpoly(v, len(v) + 1)
                rows.append(np.concatenate([v, np.zeros(L - len(v), dtype=np.int64)]))
        if not rows:
            return np.zeros((0, L), dtype=np.int64)
        return np.array(rows, dtype=np.int64)

    def chain_space(self, y, m, H, Lc=0):
        X = self.chain_rows(y, m, H)
        if Lc > 0 and m == 1:
            extra = [np.concatenate([u, np.zeros(H + 1 - len(u), dtype=np.int64)]) for u in self.U(Lc - 1)]
            if extra:
                X = np.vstack([X, np.array(extra, dtype=np.int64)]) if X.shape[0] else np.array(extra, dtype=np.int64)
        return nullspace(X, H + m)

    def randvec(self, V):
        coef = self.rng.integers(1, P, size=V.shape[0]).astype(np.int64)
        return matvec(V.T.copy(), coef)

    def useful(self, nu, j):
        Uj = self.U(j)
        if Uj.shape[0] == 0:
            return False
        return bool(np.any(matvec(Uj, nu[:j + 1].copy())))

    # ---------- adding stages ----------
    def add_stage(self, y, H, nu, extend=True):
        """Add a stage with node y, order H and functional nu (moments on P_H). Returns new order or None."""
        k = self.k
        nu = np.asarray(nu, dtype=np.int64)[:H + 1] % P
        if extend:
            while H < k:
                nxt = self._extend(y, H, nu)
                if nxt is None:
                    break
                nu, H = nxt, H + 1
        sol = self._predecessors(y, H, nu)
        if sol is None:
            return None
        beta_s, beta_a, ix = sol
        n = self.n
        sigma = matvec(self.R[ix, :].T.copy(), beta_s) if len(ix) else np.zeros(n, dtype=np.int64)
        alpha = matvec(self.R[ix, :].T.copy(), beta_a) if len(ix) else np.zeros(n, dtype=np.int64)
        row = np.zeros(n + 1, dtype=np.int64)
        for i in range(n):
            if self.c[i] == y:
                if sigma[i] != 0:
                    return None
            else:
                row[i] = sigma[i] * inv((self.c[i] - y) % P) % P
        row[n] = 1
        # A row and eta entry of the new stage: r A = alpha, r eta = nu(1)
        Anew = np.zeros((n + 1, n + 1), dtype=np.int64)
        Anew[:n, :n] = self.A
        arow = alpha.copy()
        for i in range(n):
            if row[i]:
                arow = (arow - row[i] * self.A[i, :]) % P
        Anew[n, :n] = arow
        e = (int(nu[0]) - sum(int(row[i]) * int(self.eta[i]) for i in range(n))) % P
        Rn = np.zeros((n + 1, n + 1), dtype=np.int64)
        Rn[:n, :n] = self.R
        Rn[n] = row
        nuf = np.zeros(k + 1, dtype=np.int64)
        nuf[:H + 1] = nu
        self.R, self.A = Rn, Anew
        self.eta = np.concatenate([self.eta, np.array([e], dtype=np.int64)])
        self.NU = np.vstack([self.NU, nuf[None, :]])
        self.c.append(int(y) % P)
        self.h.append(H)
        self._U, self._Uy = {}, {}
        return H

    def _predecessors(self, y, H, nu):
        """beta for sigma (functional nu o (t-y), vanishing at the y-stages) and alpha (nu o J), rows of order >= H-1."""
        if H == 0:
            return np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64)
        ix = self.idx(H - 1)
        tg = np.array([(nu[j + 1] - (y % P) * nu[j]) % P for j in range(H)], dtype=np.int64)
        ta = np.array([nu[j + 1] * INV[j + 1] % P for j in range(H)], dtype=np.int64)
        F = self.NU[ix, :H].T.copy()
        Sy = [s for s in range(self.n) if self.c[s] == y]
        if Sy:
            G = self.R[np.ix_(ix, Sy)].T.copy()
            A1 = np.vstack([F, G])
            b1 = np.concatenate([tg, np.zeros(len(Sy), dtype=np.int64)])
        else:
            A1, b1 = F, tg
        bs, ok1 = solve(A1, b1)
        ba, ok2 = solve(F, ta)
        if not (ok1 and ok2):
            return None
        return bs, ba, ix

    def _extend(self, y, h, nu):
        """nu' on P_(h+1) with nu'|P_h = nu mod M_h and nu' allowed at order h+1, or None."""
        L = h + 2
        X = self.chain_rows(y, 1, h + 1)           # psi annihilates J U_h and (t-y) U^(y)_h
        Uh = self.U(h)
        rows = [np.concatenate([x, [0]]) for x in X]
        for u in Uh:
            r = np.zeros(L + 1, dtype=np.int64)
            r[:h + 1] = u
            r[L] = (P - int(np.dot(u.astype(object), nu.astype(object)) % P)) % P
            rows.append(r)
        Mx = np.array(rows, dtype=np.int64).reshape(len(rows), L + 1)
        N = nullspace(Mx, L + 1)
        if N.shape[0] == 0 or not np.any(N[:, L]):
            return None
        while True:
            v = self.randvec(N)
            if v[L]:
                break
        v = v * inv(v[L]) % P
        return v[:L]

    # ---------- moves ----------
    def chain(self, y, m, H, Lc=0, psi=None):
        """Apply a chain move; returns a new State or None if infeasible or a stage is useless."""
        k = self.k
        if H < 1 or H + m - 1 > k:
            return None
        if psi is None:
            V = self.chain_space(y, m, H, Lc)
            if V.shape[0] == 0:
                return None
            psi = self.randvec(V)
        T = self.copy()
        for i in range(1, m + 1):
            Hi = H + i - 1
            nu = compJ(psi, m - i, Hi + 1)
            if not T.useful(nu, Hi):
                return None
            if T.add_stage(y, Hi, nu, extend=(i == m)) is None:
                raise RuntimeError("Lemma A conditions failed inside a chain move")
        T.log.append(("chain", int(y) % P, m, H, Lc))
        return T

    def special_nodes(self, m, H, maxdeg=60, rational=False):
        """Fresh nodes y where the rank of the chain constraint matrix drops below its generic value."""
        if H < 1 or H + m - 1 > self.k:
            return []
        rng = self.rng
        X0 = self.chain_rows(0, m, H, fresh=True)
        X1 = self.chain_rows(1, m, H, fresh=True)
        if X0.shape[0] == 0:
            return []
        D1 = (X1 - X0) % P   # X(y) = X0 + y D1
        if not np.any(D1):
            return []
        yr = int(rng.integers(2, P))
        r0 = rank((X0 + yr * D1) % P)
        if r0 == 0 or r0 > maxdeg:
            return []
        polys = []
        for _ in range(2):
            Lm = rng.integers(0, P, size=(r0, X0.shape[0])).astype(np.int64)
            Rm = rng.integers(0, P, size=(X0.shape[1], r0)).astype(np.int64)
            A0 = matmul(matmul(Lm, X0), Rm)
            A1 = matmul(matmul(Lm, D1), Rm)
            xs = [int(v) for v in rng.integers(2, P, size=r0 + 1)]
            ys = [det((A0 + x * A1) % P) for x in xs]
            polys.append(interpolate(xs, ys))
        g = pgcd(polys[0], polys[1])
        # strip the roots at 0 and at earlier nodes (with multiplicity)
        for c0 in set(self.c):
            lin = np.array([(-c0) % P, 1], dtype=np.int64)
            while g.shape[0] > 1 and pmod(g, lin).shape[0] == 0:
                g = _pdiv(g, lin)
        deg = g.shape[0] - 1
        if rational and deg != 1:
            return []
        out = []
        for y in roots(g, rng):
            if y == 0 or y in self.c:
                continue
            if rank((X0 + y * D1) % P) < r0:
                out.append(y)
        return out

    def signature(self):
        return (self.dims(), tuple(sorted(self.h)), self.n - len(set(self.c)))


def verify(S):
    """Independent check from (A, C, eta): returns (dim E_k, admissible at k, A eta == C eta)."""
    k, n = S.k, S.n
    _tables(k)   # needed when the system was loaded from JSON without constructing a State
    A = S.A % P
    c = np.array(S.c, dtype=np.int64)
    L = k + 1
    # pairs (column, polynomial) closed under (A, J) and (C, t), up to length k
    cur = np.zeros((1, n + L), dtype=np.int64)
    cur[0, :n] = S.eta % P
    cur[0, n] = 1
    basis = cur.copy()
    for _ in range(k):
        new = []
        for v in cur:
            col, pol = v[:n], v[n:]
            a = np.concatenate([matvec(A, col), Jpoly(pol[:L - 1], L)])
            t = np.concatenate([(c * col) % P, Tpoly(pol[:L - 1], 0, L)])
            new += [a, t]
        Bm = np.vstack([basis] + new)
        R, piv, r = rref(Bm)
        basis = R
        cur = R
    cols = basis[:, :n]
    dimE = rank(cols)
    adm = (rank(basis) == dimE) and (rank(basis[:, n:]) == L)
    ok_aeta = bool(np.all(matvec(A, S.eta % P) == (c * S.eta) % P))
    return dimE, adm, ok_aeta


# ---------------- macro moves with distinct fresh nodes (added 2026-12-11, second round) ----------------

def _pad(v, L):
    return np.concatenate([v, np.zeros(L - len(v), dtype=np.int64)])


def _polymul(a, b):
    out = np.zeros(len(a) + len(b) - 1, dtype=np.int64)
    for i, x in enumerate(a):
        if x:
            out[i:i + len(b)] = (out[i:i + len(b)] + int(x) * b) % P
    return out


def _lin(x):
    return np.array([(-x) % P, 1], dtype=np.int64)


def _apply_block(S, ys, H, funcs, tag):
    """add stages i = 1..m with node ys[i-1], order H+i-1 and functional funcs[i-1] (moments); last one extended."""
    T = S.copy()
    m = len(ys)
    for i in range(1, m + 1):
        Hi = H + i - 1
        nu = funcs[i - 1]
        if not T.useful(nu, Hi):
            return None
        if T.add_stage(ys[i - 1], Hi, nu, extend=(i == m)) is None:
            raise RuntimeError(f"Lemma A conditions failed inside a {tag} move")
    T.log.append((tag, tuple(int(y) for y in ys), m, H, 0))
    return T


def jchain_distinct(S, ys, H):
    """J-chain with distinct fresh nodes ys: functionals psi o J^(m-i); psi annihilates
    J^m U_(H-1) + sum_i J^(m-i) (t - y_i) U_(H+i-2)."""
    m = len(ys)
    if H < 1 or H + m - 1 > S.k:
        return None
    L = H + m
    rows = []
    for u in S.U(H - 1):
        v = u
        for _ in range(m):
            v = Jpoly(v, len(v) + 1)
        rows.append(_pad(v, L))
    for i in range(1, m + 1):
        for u in S.U(H + i - 2):
            v = Tpoly(u, ys[i - 1], len(u) + 1)
            for _ in range(m - i):
                v = Jpoly(v, len(v) + 1)
            rows.append(_pad(v, L))
    V = nullspace(np.array(rows, dtype=np.int64).reshape(len(rows), L), L)
    if V.shape[0] == 0:
        return None
    psi = S.randvec(V)
    funcs = [compJ(psi, m - i, H + i) for i in range(1, m + 1)]
    return _apply_block(S, ys, H, funcs, "jchain")


def layer(S, xs, H):
    """Layer (multiplication chain) with distinct fresh nodes xs: stage i has order H+i-1 and functional
    psi o p_i, p_i = prod_(u > i) (t - x_u); psi on P_(H+m-1) annihilates p_0 U_(H-1) + sum_i p_i J U_(H+i-2)."""
    m = len(xs)
    if H < 1 or H + m - 1 > S.k:
        return None
    L = H + m
    p = [None] * (m + 1)
    p[m] = np.ones(1, dtype=np.int64)
    for i in range(m - 1, -1, -1):
        p[i] = _polymul(p[i + 1], _lin(xs[i]))          # p_i = prod_(u > i) (t - x_u), x_u = xs[u-1]
    rows = [_pad(_polymul(p[0], u), L) for u in S.U(H - 1)]
    for i in range(1, m + 1):
        for u in S.U(H + i - 2):
            rows.append(_pad(_polymul(p[i], Jpoly(u, len(u) + 1)), L))
    V = nullspace(np.array(rows, dtype=np.int64).reshape(len(rows), L), L)
    if V.shape[0] == 0:
        return None
    psi = S.randvec(V)
    funcs = []
    for i in range(1, m + 1):
        Hi = H + i - 1
        mom = np.zeros(Hi + 1, dtype=np.int64)
        for j in range(Hi + 1):
            q = _pad(np.concatenate([np.zeros(j, dtype=np.int64), p[i]]), L)   # t^j p_i
            mom[j] = int(np.dot(q.astype(object), psi.astype(object)) % P)
        funcs.append(mom)
    return _apply_block(S, xs, H, funcs, "layer")
