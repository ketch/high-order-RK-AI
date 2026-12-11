"""Independent implementation (checker A) of the distinct-node one-end U-game of growth_measure/NOTES.md Section 1,
written from the definitions in relaxed_games/NOTES.md Section 0 (does not import the author's code).

State: U[j], j = 0..k, subspace of P_j (RREF rows of length k+1).  Initially U_j = P_j.
Move (x, H, nu): nu a functional on P_H (vector of length k+1, zero beyond H) that kills
W_x(H) = J U_(H-1) + (t-x) U_(H-1) but not U_H; then U_j <- U_j cap ker(nu|P_j) for j <= H.
"""
import random
from gf import rref, rank, nullspace, dot, in_span, Jop, tmul, deriv, intersect_ker, intersect, inv


class Game:
    def __init__(self, k, q):
        assert k + 1 < q
        self.k, self.q = k, q
        self.U = [[[1 if i == l else 0 for i in range(k + 1)] for l in range(j + 1)] for j in range(k + 1)]
        self.nodes, self.orders, self.cuts = [], [], []

    def copy(self):
        g = Game.__new__(Game)
        g.k, g.q = self.k, self.q
        g.U = [[list(r) for r in B] for B in self.U]
        g.nodes, g.orders, g.cuts = list(self.nodes), list(self.orders), list(self.cuts)
        return g

    def u(self):
        return [len(B) for B in self.U]

    # ---- spaces
    def W(self, H, x):
        if H == 0:
            return []
        q = self.q
        rows = [Jop(f, q) for f in self.U[H - 1]] + [tmul(f, q, x) for f in self.U[H - 1]]
        return rref(rows, q)

    def dimW(self, H, x):
        return len(self.W(H, x))

    def ann(self, j):
        """annihilator of U_j inside P_j, as vectors of length k+1 supported on 0..j."""
        k, q = self.k, self.q
        rows = [r[:j + 1] for r in self.U[j]]
        N = nullspace(rows, j + 1, q)
        return [v + [0] * (k - j) for v in N]

    def delta(self, j, B=None):
        """Delta(U) = {g in P_(j-1): g, Jg, tg in U} for U = U_j (or span(B) in P_j)."""
        k, q = self.k, self.q
        if j == 0:
            return []
        if B is None:
            Phi = self.ann(j)
        else:
            rows = [r[:j + 1] for r in B]
            Phi = [v + [0] * (k - j) for v in nullspace(rows, j + 1, q)]
        basis = [[1 if i == l else 0 for i in range(k + 1)] for l in range(j)]
        # linear map g -> (phi(g), phi(Jg), phi(tg))_phi on coordinates 0..j-1
        M = []
        for ph in Phi:
            M.append([dot(ph, e, q) for e in basis])
            M.append([dot(ph, Jop(e, q), q) for e in basis])
            M.append([dot(ph, tmul(e, q, 0), q) for e in basis])
        N = nullspace(M, j, q)
        return rref([v + [0] * (k + 1 - j) for v in N], q)

    def T(self, j, x):
        """T_x(U_j) = {h in U_j : h(0) = 0, ((t-x)h)' in U_j}."""
        k, q = self.k, self.q
        B = self.U[j]
        if not B:
            return []
        Phi = self.ann(j)
        cols = []
        for b in B:
            d = deriv(tmul(b, q, x), q)
            cols.append([b[0]] + [dot(ph, d, q) for ph in Phi])
        # conditions on coefficients c: sum c_i cols[i][r] = 0 for each r
        nr = len(cols[0])
        M = [[cols[i][r] for i in range(len(B))] for r in range(nr)]
        N = nullspace(M, len(B), q)
        return rref([[sum(c[i] * B[i][l] for i in range(len(B))) % q for l in range(k + 1)] for c in N], q)

    # ---- moves
    def apply(self, x, H, nu, check=True):
        """apply a move, checking legality; returns L."""
        k, q = self.k, self.q
        nu = [v % q for v in nu]
        assert len(nu) == k + 1
        assert 0 <= x < q, "node out of range"
        assert all(v == 0 for v in nu[H + 1:]), "nu not supported on P_H"
        assert x not in self.nodes, "repeated node"
        for w in self.W(H, x):
            assert dot(w, nu, q) == 0, "nu does not kill W_x(H)"
        assert any(dot(b, nu, q) for b in self.U[H]), "nu does not cut U_H"
        dropped = []
        newU = list(self.U)
        for j in range(H + 1):
            nb = intersect_ker(self.U[j], nu, q)
            if len(nb) < len(self.U[j]):
                dropped.append(j)
            newU[j] = nb
        L = dropped[0]
        assert dropped == list(range(L, H + 1)), "levels cut do not form [L, H]"
        self.U = newU
        self.nodes.append(x)
        self.orders.append(H)
        self.cuts.append((L, H))
        if check:
            self.check_closure()
        return L

    def check_closure(self):
        q = self.q
        for j in range(1, self.k + 1):
            for f in self.U[j - 1]:
                for g in (f, tmul(f, q, 0), Jop(f, q)):
                    assert in_span(self.U[j], g, q), "closure violated"

    def d(self):
        return [sum(1 for H in self.orders if H < j) for j in range(self.k + 1)]

    # ---- helpers for random play
    def random_move(self, rng, Lmode='random', prefer_special=0.0):
        """random legal move (x, H, nu) or None."""
        k, q = self.k, self.q
        unused = [x for x in range(1, q) if x not in self.nodes]
        if not self.nodes:
            unused = [0]
        opts = []
        for H in range(1, k + 1):
            if not self.U[H]:
                continue
            dims = {x: self.dimW(H, x) for x in unused}
            gen = max(dims.values()) if dims else None
            for x in unused:
                if dims[x] < len(self.U[H]):
                    opts.append((H, x, dims[x] < gen))
        if not opts:
            return None
        sp = [o for o in opts if o[2]]
        if sp and rng.random() < prefer_special:
            H, x, _ = rng.choice(sp)
        else:
            H, x, _ = rng.choice(opts)
        # choose L
        Ls = list(range(0, H + 1))
        rng.shuffle(Ls)
        for L in Ls:
            rows = [w[:H + 1] for w in self.W(H, x)]
            if L >= 1:
                rows += [b[:H + 1] for b in self.U[L - 1]]
            N = nullspace(rows, H + 1, q)
            N = [v + [0] * (k - H) for v in N]
            good = [v for v in N if any(dot(b, v, q) for b in self.U[L])] if self.U[L] else []
            if not good:
                continue
            for _ in range(20):
                nu = [0] * (k + 1)
                for v in N:
                    c = rng.randrange(q)
                    nu = [(a + c * b) % q for a, b in zip(nu, v)]
                if any(dot(b, nu, q) for b in self.U[L]):
                    return x, H, nu
        return None
