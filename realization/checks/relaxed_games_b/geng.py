# geng.py -- independent engine (checker B) for the distinct-node one-end game over F_q.
# Written from the definition in growth_measure/NOTES.md Section 1 / relaxed_games/NOTES.md Section 0 only.
#
# P_j = polynomials of degree <= j, stored as coefficient vectors of length k+1 (index i = coefficient of t^i).
# State: U_0, ..., U_k, U_j a subspace of P_j, initially U_j = P_j.
# Move (x, H, nu): x a node (all nodes of a play distinct), H the order, nu a functional on P_H
#   (nu(p) = sum_i nu[i] p[i]); nu must kill W_x(H) = J U_(H-1) + (t-x) U_(H-1) and must not kill U_H.
#   Then U_j <- U_j cap ker nu for all j <= H.
# d_j = number of stages of order < j.

class Game:
    def __init__(self, k, q, check_closure=True):
        self.k, self.q = k, q
        assert q > k + 1, "need 1..k+1 invertible mod q for J"
        self.inv = [0] + [pow(i, q - 2, q) for i in range(1, q)]
        n = k + 1
        self.U = [[[1 if i == r else 0 for i in range(n)] for r in range(j + 1)] for j in range(k + 1)]
        self.used = set()
        self.orders = []
        self.check_closure = check_closure

    # ---------- linear algebra mod q ----------
    def rref(self, rows):
        q = self.q
        M = [[v % q for v in r] for r in rows]
        out = []
        if not M:
            return out
        n = len(M[0])
        r = 0
        for c in range(n):
            p = None
            for i in range(r, len(M)):
                if M[i][c]:
                    p = i
                    break
            if p is None:
                continue
            M[r], M[p] = M[p], M[r]
            iv = self.inv[M[r][c]]
            M[r] = [(v * iv) % q for v in M[r]]
            for i in range(len(M)):
                if i != r and M[i][c]:
                    f = M[i][c]
                    Mr = M[r]
                    M[i] = [(a - f * b) % q for a, b in zip(M[i], Mr)]
            r += 1
            if r == len(M):
                break
        return M[:r]

    def rank(self, rows):
        return len(self.rref(rows))

    def dot(self, a, b):
        return sum(x * y for x, y in zip(a, b)) % self.q

    def J(self, v):
        assert v[self.k] % self.q == 0, "J applied outside P_(k-1)"
        w = [0] * (self.k + 1)
        for i in range(self.k):
            if v[i]:
                w[i + 1] = (v[i] * self.inv[i + 1]) % self.q
        return w

    def tmx(self, v, x):
        assert v[self.k] % self.q == 0, "t applied outside P_(k-1)"
        q = self.q
        w = [0] * (self.k + 1)
        for i in range(self.k):
            if v[i]:
                w[i + 1] = (w[i + 1] + v[i]) % q
                w[i] = (w[i] - x * v[i]) % q
        return w

    # ---------- the game ----------
    def W(self, x, H, U=None):
        U = self.U if U is None else U
        if H == 0:
            return []
        B = U[H - 1]
        return self.rref([self.J(b) for b in B] + [self.tmx(b, x) for b in B])

    def dims(self, U=None):
        U = self.U if U is None else U
        return [len(b) for b in U]

    def slack(self, x, H):
        return len(self.U[H]) - len(self.W(x, H))

    def generic_slack(self, H):
        # dim W_x(H) for generic x = max over x in F_q^* (the rank-drop locus has degree < q-1 here)
        return len(self.U[H]) - max(len(self.W(x, H)) for x in range(1, self.q))

    def is_legal(self, x, H, nu, distinct=True):
        q = self.q
        if distinct and x % q in self.used:
            return False, "node reused"
        if not (0 <= H <= self.k):
            return False, "bad order"
        if any(nu[i] % q for i in range(H + 1, self.k + 1)):
            return False, "nu not on P_H"
        for w in self.W(x, H):
            if self.dot(nu, w):
                return False, "nu does not kill W_x(H)"
        if all(self.dot(nu, u) == 0 for u in self.U[H]):
            return False, "nu kills U_H"
        return True, ""

    def restrict(self, B, nu):
        q = self.q
        vals = [self.dot(nu, b) for b in B]
        piv = next((i for i, a in enumerate(vals) if a), None)
        if piv is None:
            return B, False
        ip = self.inv[vals[piv]]
        new = []
        for i, b in enumerate(B):
            if i == piv:
                continue
            f = (vals[i] * ip) % q
            new.append([(a - f * c) % q for a, c in zip(b, B[piv])])
        return self.rref(new), True

    def apply(self, x, H, nu, distinct=True):
        """Check and apply a move; return (L, H). Raises on an illegal move (fail fast)."""
        ok, why = self.is_legal(x, H, nu, distinct)
        if not ok:
            raise ValueError("illegal move x=%d H=%d: %s" % (x, H, why))
        cut = []
        for j in range(H + 1):
            self.U[j], c = self.restrict(self.U[j], nu)
            if c:
                cut.append(j)
        L = cut[0]
        assert cut == list(range(L, H + 1)), "cut levels not an interval ending at H: %s" % cut
        self.used.add(x % self.q)
        self.orders.append(H)
        if self.check_closure:
            self.closure_ok()
        return L, H

    def closure_ok(self):
        # (F1): U_(j-1) + t U_(j-1) + J U_(j-1) inside U_j, and U_j inside P_j
        for j in range(self.k + 1):
            for b in self.U[j]:
                assert all(v == 0 for v in b[j + 1:]), "U_j not in P_j"
        for j in range(1, self.k + 1):
            r = len(self.U[j])
            gen = []
            for b in self.U[j - 1]:
                gen += [b, self.J(b), self.tmx(b, 0)]
            assert self.rank(self.U[j] + gen) == r, "closure fails at level %d" % j

    def d(self):
        return [sum(1 for h in self.orders if h < j) for j in range(self.k + 1)]

    def copy(self):
        g = Game.__new__(Game)
        g.k, g.q, g.inv = self.k, self.q, self.inv
        g.U = [[r[:] for r in B] for B in self.U]
        g.used = set(self.used)
        g.orders = list(self.orders)
        g.check_closure = self.check_closure
        return g

    # functionals cutting exactly [L, H]: nu kills W_x(H) + U_(L-1) but not U_L
    def ann_basis(self, S, H):
        """Basis of the functionals on P_H (as length-(k+1) vectors) that kill span S."""
        q = self.q
        n = H + 1
        R = self.rref([s[:n] for s in S]) if S else []
        piv = []
        for r in R:
            piv.append(next(i for i, v in enumerate(r) if v))
        free = [c for c in range(n) if c not in piv]
        out = []
        for f in free:
            nu = [0] * (self.k + 1)
            nu[f] = 1
            for r, p in zip(R, piv):
                nu[p] = (-r[f]) % q
            out.append(nu)
        # check
        for nu in out:
            for s in S:
                assert self.dot(nu, s) == 0
        return out
