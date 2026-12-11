# Independent engine (checker B) for the one-end problem, modulo the prime Q = 2^61 - 1.
# Written from the definitions, without reading realization/growth_measure/*.py.
#
# Polynomials of degree <= k: coefficient vectors (1, t, ..., t^k). Functionals: value vectors on monomials.
# Two layers:
#  * UGame: the distinct-node game on the spaces U_j (annihilators of the functionals of rows of order j).
#  * System: an actual (A, C, eta) modulo Q, built stage by stage with Lemma A (iii); rows, functionals,
#    and repeated nodes are handled on the actual matrices. verify() recomputes admissibility and
#    d_j = dim F_j from the columns w(A,C)eta and the polynomials w(J,t)1 directly (closure of pairs).
import random

Q = (1 << 61) - 1


def inv(a):
    return pow(a % Q, Q - 2, Q)


def rref(rows, ncols):
    """Row-reduce a list of vectors; return (basis rows, pivot columns)."""
    M = [[x % Q for x in r] for r in rows]
    piv = []
    r = 0
    for c in range(ncols):
        p = None
        for i in range(r, len(M)):
            if M[i][c]:
                p = i
                break
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        iv = inv(M[r][c])
        M[r] = [x * iv % Q for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [(x - f * y) % Q for x, y in zip(M[i], M[r])]
        piv.append(c)
        r += 1
        if r == len(M):
            break
    return M[:r], piv


def rank(rows, ncols):
    return len(rref(rows, ncols)[0])


def nullspace(rows, ncols):
    """Basis of {v : row . v = 0 for all rows}."""
    R, piv = rref(rows, ncols)
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for f in free:
        v = [0] * ncols
        v[f] = 1
        for i, c in enumerate(piv):
            v[c] = (-R[i][f]) % Q
        basis.append(v)
    return basis


def rand_comb(basis, n, rng):
    v = [0] * n
    for b in basis:
        a = rng.randrange(1, Q)
        v = [(x + a * y) % Q for x, y in zip(v, b)]
    return v


def dot(u, v):
    return sum(a * b for a, b in zip(u, v)) % Q


# ---------- polynomial operations on coefficient vectors of length k+1 ----------

def J(f):
    """integral from 0; f has degree < len(f)-1 (top coefficient must be 0)."""
    n = len(f)
    assert f[-1] % Q == 0, "J would overflow the degree"
    g = [0] * n
    for i in range(n - 1):
        g[i + 1] = f[i] * inv(i + 1) % Q
    return g


def mul_t_minus(f, x):
    n = len(f)
    assert f[-1] % Q == 0
    g = [0] * n
    for i in range(n - 1):
        g[i + 1] = (g[i + 1] + f[i]) % Q
        g[i] = (g[i] - x * f[i]) % Q
    return g


def deg_ok(f, H):
    return all(c % Q == 0 for c in f[H + 1:])


# ---------- the distinct-node U-game ----------

class UGame:
    """State: U[j] = basis of U_j inside P_j (vectors of length k+1). Stages: list of (node, order, nu)."""

    def __init__(self, k):
        self.k = k
        self.U = [[self.e(i) for i in range(j + 1)] for j in range(k + 1)]
        self.stages = []

    def e(self, i):
        v = [0] * (self.k + 1)
        v[i] = 1
        return v

    def copy(self):
        g = UGame.__new__(UGame)
        g.k = self.k
        g.U = [list(u) for u in self.U]
        g.stages = list(self.stages)
        return g

    def dims(self):
        return [len(u) for u in self.U]

    def W(self, x, H, L):
        k = self.k
        W = []
        if H >= 1:
            for f in self.U[H - 1]:
                W.append(J(f))
                W.append(mul_t_minus(f, x))
        if L >= 1:
            W.extend(self.U[L - 1])
        return W

    def legal_nus(self, x, H, L):
        """Basis of functionals nu on P_H (length k+1, zero beyond H) vanishing on W."""
        k = self.k
        rows = [w[:H + 1] for w in self.W(x, H, L)]
        ns = nullspace(rows, H + 1)
        return [v + [0] * (k - H) for v in ns]

    def move(self, x, H, L, rng, extend=True):
        """Generic move: random nu in the legal set at level H (must not vanish on U_H),
        then greedy extension to higher orders. Returns new game or None."""
        k = self.k
        B = self.legal_nus(x, H, L)
        if not B:
            return None
        nu = rand_comb(B, k + 1, rng)
        if all(dot(nu, u) == 0 for u in self.U[H]):
            return None  # no hyperplane of U_H (nu vanishes on U_H for every legal nu, generically)
        h = H
        while extend and h < k:
            # nu' on P_{h+1} vanishing on W(x, h+1, L) and agreeing with nu on U_h
            Wn = [w[:h + 2] for w in self.W(x, h + 1, L)]
            n = h + 2
            # unknowns nu'_0..nu'_{h+1}; equations: nu'.w = 0, nu'.u = nu.u for u in U_h
            rows = [w + [0] for w in Wn] + [u[:n] + [(-dot(nu, u)) % Q] for u in self.U[h]]
            # homogeneous with extra coordinate s; need solutions with s = 1
            ns = nullspace(rows, n + 1)
            sol = [v for v in ns if v[n] % Q]
            if not sol:
                break
            # particular solution with s = 1 plus random kernel part (s = 0 combos)
            p = sol[0]
            p = [c * inv(p[n]) % Q for c in p]
            ker = [[(c - v[n] * pc) % Q for c, pc in zip(v, p)] for v in ns]
            ker = [v for v in ker if any(v)]
            nup = p
            for v in ker:
                a = rng.randrange(Q)
                nup = [(c + a * d) % Q for c, d in zip(nup, v)]
            nu = nup[:n] + [0] * (k + 1 - n)
            h += 1
        g = self.copy()
        for j in range(0, h + 1):
            vals = [dot(nu, u) for u in g.U[j]]
            if not any(vals):
                continue
            # kernel of nu on U_j
            i0 = next(i for i, v in enumerate(vals) if v)
            piv = g.U[j][i0]
            ivp = inv(vals[i0])
            newU = []
            for i, u in enumerate(g.U[j]):
                if i == i0:
                    continue
                f = vals[i] * ivp % Q
                newU.append([(a - f * b) % Q for a, b in zip(u, piv)])
            g.U[j] = newU
        g.stages.append((x, h, nu))
        return g

    def d(self):
        k = self.k
        return [sum(1 for (_, h, _) in self.stages if h < j) for j in range(k + 1)]


# ---------- actual systems ----------

class System:
    """(A, C, eta) modulo Q, stages added by Lemma A (iii). k = top level of interest."""

    def __init__(self, k):
        self.k = k
        self.A = []   # list of rows (each row has length = index)
        self.c = []
        self.eta = []
        self._cols = None

    def n(self):
        return len(self.c)

    def columns(self):
        """pairs (column, polynomial) for C^i eta, i <= k (polynomial t^i)."""
        n = self.n()
        cols = []
        v = list(self.eta)
        for i in range(self.k + 1):
            cols.append(v)
            v = [ci * vi % Q for ci, vi in zip(self.c, v)]
        return cols

    def Amul(self, v):
        n = self.n()
        return [sum(self.A[i][j] * v[j] for j in range(i)) % Q for i in range(n)]

    def closure(self, K=None):
        """V_j = span of (w eta, w^) for |w| <= j, j = 0..K, as rref bases of length n + K + 1."""
        K = self.k if K is None else K
        n = self.n()
        N = n + K + 1
        start = list(self.eta) + [1] + [0] * K
        V = [rref([start], N)[0]]
        for j in range(1, K + 1):
            new = list(V[-1])
            for r in V[-1]:
                col, pol = r[:n], r[n:]
                a = self.Amul(col) + J(pol)
                cc = [ci * x % Q for ci, x in zip(self.c, col)] + mul_t_minus(pol, 0)
                new.append(a)
                new.append(cc)
            V.append(rref(new, N)[0])
        return V

    def verify(self, K=None):
        """Return (admissible at K, [dim F_j], [dim E_j])."""
        K = self.k if K is None else K
        n = self.n()
        V = self.closure(K)
        dF, dE, adm = [], [], True
        for j, Vj in enumerate(V):
            Ecols = rank([r[:n] for r in Vj], n)
            # F_j: elements with polynomial 0 -> dim V_j - rank of polynomial parts
            polrank = rank([r[n:] for r in Vj], K + 1)
            dF.append(len(Vj) - polrank)
            dE.append(Ecols)
            if Ecols != len(Vj):
                adm = False   # a pair with zero column and nonzero polynomial
        return adm, dF, dE

    def F_space(self, j, V=None):
        """Columns with polynomial 0 among the pairs of V_j."""
        n = self.n()
        V = V or self.closure(j)
        Vj = V[j]
        # find combinations with zero polynomial: nullspace of the polynomial parts (transposed)
        m = len(Vj)
        if m == 0:
            return []
        P = [[Vj[r][n + i] for r in range(m)] for i in range(len(Vj[0]) - n)]
        coeffs = nullspace(P, m)
        out = []
        for cf in coeffs:
            out.append([sum(cf[r] * Vj[r][i] for r in range(m)) % Q for i in range(n)])
        return out

    def rows_of_order(self, j, support, V=None):
        """Basis of rows supported on `support` (set of stage indices) of order j
        (= annihilating F_j). Returns list of (row, functional on P_j as values on t^0..t^j)."""
        n = self.n()
        if n == 0:
            return []
        F = self.F_space(j, V)
        sup = sorted(support)
        if not sup:
            return []
        # unknowns r_s for s in sup; equations r . f = 0
        rows = [[f[s] for s in sup] for f in F]
        ns = nullspace(rows, len(sup))
        cols = self.columns()
        out = []
        for v in ns:
            r = [0] * n
            for s, a in zip(sup, v):
                r[s] = a
            fun = [dot(r, cols[i]) for i in range(j + 1)]
            out.append((r, fun))
        return out

    def add_stage(self, y, H, nu, rng, alpha=None, sigma=None, free_on_y=True):
        """Lemma A (iii): new stage with node y, order H, functional nu (values on t^0..t^H).
        Finds rows alpha (order H-1, functional nu o J) and sigma (order H-1, functional nu o (t-y),
        vanishing on earlier stages with node y) with random kernel parts. Returns False if impossible."""
        n = self.n()
        k = self.k
        if H >= 1:
            V = self.closure(H - 1)
            fJ = [nu[i + 1] * inv(i + 1) % Q for i in range(H)]          # nu(J t^i) = nu(t^{i+1})/(i+1)
            fT = [(nu[i + 1] - y * nu[i]) % Q for i in range(H)]          # nu((t-y) t^i)
            allst = set(range(n))
            Sy = {i for i in range(n) if self.c[i] == y % Q}
            a = self._row_with(H - 1, allst, fJ, V, rng) if alpha is None else alpha
            s = self._row_with(H - 1, allst - Sy, fT, V, rng) if sigma is None else sigma
            if a is None or s is None:
                return False
        else:
            a = [0] * n
            s = [0] * n
            Sy = {i for i in range(n) if self.c[i] == y % Q}
        r = [0] * n
        for i in range(n):
            if i in Sy:
                assert s[i] % Q == 0
                r[i] = rng.randrange(Q) if free_on_y else 0
            else:
                r[i] = s[i] * inv(self.c[i] - y) % Q
        rA = [sum(r[l] * self.A[l][i] for l in range(i + 1, n)) % Q for i in range(n)]
        newrow = [(ai - bi) % Q for ai, bi in zip(a, rA)]
        etam = (nu[0] - dot(r, self.eta)) % Q
        self.A.append(newrow)
        self.c.append(y % Q)
        self.eta.append(etam)
        return True

    def _row_with(self, j, support, fun, V, rng):
        """A random row supported on `support` of order j with the given functional, or None."""
        B = self.rows_of_order(j, support, V)
        n = self.n()
        if not B:
            return [0] * n if not any(f % Q for f in fun) else None
        m = len(B)
        # solve sum lam_i fun_i = fun
        rows = [[B[i][1][l] for i in range(m)] + [(-fun[l]) % Q] for l in range(j + 1)]
        ns = nullspace(rows, m + 1)
        sol = [v for v in ns if v[m] % Q]
        if not sol:
            return None
        p = sol[0]
        p = [c * inv(p[m]) % Q for c in p]
        lam = p[:m]
        for v in ns:
            w = [(cv - v[m] * pc) % Q for cv, pc in zip(v, p)]
            a = rng.randrange(Q)
            lam = [(x + a * y_) % Q for x, y_ in zip(lam, w[:m])]
        return [sum(lam[i] * B[i][0][s] for i in range(m)) % Q for s in range(n)]

    def functionals(self, j, support=None):
        """Span of functionals (on P_j) of rows of order j supported on `support`."""
        n = self.n()
        support = set(range(n)) if support is None else support
        return [f for (_, f) in self.rows_of_order(j, support)]

    def legal_nus(self, y, H):
        """Basis of nu in P_H^* with nu o J in M_{H-1} and nu o (t-y) in M^{(y)}_{H-1} (Lemma A)."""
        n = self.n()
        if H == 0:
            return [[1]]
        M = self.functionals(H - 1)
        Sy = {i for i in range(n) if self.c[i] == y % Q}
        My = self.functionals(H - 1, set(range(n)) - Sy)
        # unknowns: nu_0..nu_H, lam (len M), mu (len My)
        nv = H + 1
        nl, nm = len(M), len(My)
        N = nv + nl + nm
        rows = []
        for i in range(H):   # coefficient of functional on t^i
            row = [0] * N
            row[i + 1] = inv(i + 1)                      # nu(J t^i)
            for a in range(nl):
                row[nv + a] = (-M[a][i]) % Q
            rows.append(row)
            row = [0] * N
            row[i + 1] = (row[i + 1] + 1) % Q            # nu((t-y) t^i)
            row[i] = (row[i] - y) % Q
            for a in range(nm):
                row[nv + nl + a] = (-My[a][i]) % Q
            rows.append(row)
        ns = nullspace(rows, N)
        B = [v[:nv] for v in ns]
        return rref(B, nv)[0] if B else []
