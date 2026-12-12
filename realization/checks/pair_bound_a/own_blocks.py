"""Independent block analysis for check A of realization/pair_bound/NOTES.md (own code; only the play files are read).

Everything is computed modulo P = 2147483579 from (A, nodes, eta) alone (the stored NU, orders and d are used only as
cross-checks of the result):
  Ehat_j = span{(w(A,C) eta, w(J,t) 1) : |w| <= j}  in K^n x P_K, built as Ehat_j = Ehat_(j-1) + Ahat N + Chat N
           (N = the vectors added at step j-1; Ahat(v,f) = (Av, Jf), Chat(v,f) = (Cv, tf)).
  F_j = {v : (v,0) in Ehat_j}; stage order h_s = largest j <= K with s not a leading (first nonzero) index of F_j.
  U_j(s) = {f : (v,f) in Ehat_j with v_0 = ... = v_s = 0}  (annihilator of the functionals of the rows of order >= j
           on stages <= s; derivation in CHECK.md, no admissibility needed); u_j(s) = dim.
  Level k: new = cuts U_k, down = cuts U_(k+1) but not U_k; alpha/beta/rho by h_s = k, k+1, >= k+2.
  Exact block = maximal run of stages s >= 1 without alpha, beta, down stage; a = stage before it, b = last new stage.
  Operators on the dual Q* = U_k(a)/U_k(b) ~ U_(k+1)(a)/U_(k+1)(b) (inclusion): J* = incl^-1 o J, t* = incl^-1 o t
  (transposes of sigma and tau).  rank(sigma|G_c) = rank(J* on ker(t* - c)).  e = 1 iff the coefficient of t vanishes on
  U_(k+1)(b).  dker = q - rank J*.  delta = kappa + e - dker, excess = q - kappa - e.
Fail-fast checks: admissibility (no (0,f), f != 0, in Ehat_j), u_j(0) = j, stored orders and d reproduced, block dims,
kappa constant on the block, J*^2 = 0, [J*, t*] = 0, t* diagonalizable with the nodes of the new stages as eigenvalues,
delta >= 0, Lemma D.
"""
import json
from fractions import Fraction
import numpy as np

P = 2147483579


def modp(x):
    if isinstance(x, int):
        return x % P
    fr = Fraction(str(x))
    return fr.numerator % P * pow(fr.denominator % P, P - 2, P) % P


def load(path):
    d = json.load(open(path))
    K = int(d['k'])
    if 'P' in d and int(d['P']) != P:
        raise ValueError('prime mismatch')
    if d.get('field', 'Q') != 'Q':
        raise ValueError('number field')
    nodes = d['nodes'] if 'nodes' in d else d['c']
    A = [[modp(x) for x in row] for row in d['A']]
    c = [modp(x) for x in nodes]
    eta = [modp(x) for x in d['eta']]
    return K, A, c, eta, d


def mulmod(M, X):
    """(M @ X) mod P for int64 arrays with entries in [0, P), via 16-bit splitting (no overflow for inner dim < 2^15)."""
    M0 = M & 0xFFFF
    M1 = M >> 16
    lo = (M0 @ X) % P
    hi = (M1 @ X) % P
    return (hi * 65536 + lo) % P


class Echelon:
    """Row echelon basis mod P (rows), with pivots = first nonzero column; add() reduces and inserts."""

    def __init__(self, ncol):
        self.ncol = ncol
        self.rows = {}  # pivot -> row (pivot entry 1)

    def reduce(self, v):
        v = v % P
        while True:
            nz = np.nonzero(v)[0]
            if len(nz) == 0:
                return v, None
            p = int(nz[0])
            if p in self.rows:
                v = (v - int(v[p]) * self.rows[p]) % P
            else:
                return v, p

    def add(self, v):
        v, p = self.reduce(v)
        if p is None:
            return False
        v = v * pow(int(v[p]), P - 2, P) % P
        self.rows[p] = v
        return True

    def dim(self):
        return len(self.rows)


def rank_rows(rows, ncol):
    E = Echelon(ncol)
    for r in rows:
        E.add(np.array(r, dtype=np.int64))
    return E.dim()


def rref_rows(rows, ncol):
    """basis (list of arrays) of the row span"""
    E = Echelon(ncol)
    for r in rows:
        E.add(np.array(r, dtype=np.int64))
    return [E.rows[p] for p in sorted(E.rows)]


def solve_in_basis(Bas, vecs, ncol):
    """coefficients x with sum x_i Bas[i] = v for each v (fail if not in the span); Bas independent."""
    m = len(Bas)
    # augmented elimination on columns: build matrix rows = Bas, track combination
    E = {}
    comb = {}
    for i, b in enumerate(Bas):
        v = np.array(b, dtype=np.int64) % P
        cvec = np.zeros(m, dtype=np.int64)
        cvec[i] = 1
        while True:
            nz = np.nonzero(v)[0]
            if len(nz) == 0:
                raise RuntimeError('basis dependent')
            p = int(nz[0])
            if p in E:
                f = int(v[p])
                v = (v - f * E[p]) % P
                cvec = (cvec - f * comb[p]) % P
            else:
                inv = pow(int(v[p]), P - 2, P)
                E[p] = v * inv % P
                comb[p] = cvec * inv % P
                break
    out = []
    for w in vecs:
        v = np.array(w, dtype=np.int64) % P
        x = np.zeros(m, dtype=np.int64)
        while True:
            nz = np.nonzero(v)[0]
            if len(nz) == 0:
                break
            p = int(nz[0])
            if p not in E:
                raise RuntimeError('vector not in span')
            f = int(v[p])
            v = (v - f * E[p]) % P
            x = (x + f * comb[p]) % P
        out.append(x)
    return np.array(out, dtype=np.int64).T  # column i = coefficients of vecs[i]


def matmul_small(X, Y):
    return np.array((X.astype(object).dot(Y.astype(object))) % P, dtype=np.int64)


def nullspace(M):
    """basis of {x : M x = 0} (M q x q, mod P), as columns"""
    M = np.array(M, dtype=np.int64) % P
    r, ccount = M.shape
    A = M.copy()
    piv = []
    row = 0
    for col in range(ccount):
        pr = None
        for i in range(row, r):
            if A[i, col] % P:
                pr = i
                break
        if pr is None:
            continue
        A[[row, pr]] = A[[pr, row]]
        A[row] = A[row] * pow(int(A[row, col]), P - 2, P) % P
        for i in range(r):
            if i != row and A[i, col]:
                A[i] = (A[i] - int(A[i, col]) * A[row]) % P
        piv.append(col)
        row += 1
        if row == r:
            break
    free = [j for j in range(ccount) if j not in piv]
    N = []
    for fcol in free:
        x = np.zeros(ccount, dtype=np.int64)
        x[fcol] = 1
        for i, pc in enumerate(piv):
            x[pc] = (-A[i, fcol]) % P
        N.append(x)
    return np.array(N, dtype=np.int64).T if N else np.zeros((ccount, 0), dtype=np.int64)


def matrank(M):
    M = np.array(M, dtype=np.int64)
    if M.size == 0:
        return 0
    return M.shape[1] - nullspace(M).shape[1]


class System:
    def __init__(self, path, check_stored=True):
        K, A, c, eta, d = load(path)
        self.path = path
        self.K = K
        self.n = n = len(eta)
        self.c = c
        A = np.array(A, dtype=np.int64)
        C = np.array(c, dtype=np.int64)
        L = K + 1
        self.L = L
        ncol = n + L
        invs = [0] + [pow(i, P - 2, P) for i in range(1, L + 1)]
        # Ehat_j as echelon with column order (v_0..v_(n-1), f_0..f_K)
        E = Echelon(ncol)
        start = np.zeros(ncol, dtype=np.int64)
        start[:n] = eta
        start[n] = 1
        E.add(start)
        newv = [start]
        self.U = []       # U[j] = list of (pivot, f-part) of echelon rows, pivot in stage order
        self.lead = []    # lead[j] = set of leading stages of F_j
        snap = [dict(E.rows)]
        for j in range(1, K + 1):
            if not newv:
                break
            X = np.array(newv, dtype=np.int64).T  # ncol x m
            V = X[:n]
            Fp = X[n:]
            AV = mulmod(A, V)
            CV = (C[:, None] * V) % P
            JF = np.zeros_like(Fp)
            JF[1:] = (Fp[:-1] * np.array(invs[1:L], dtype=np.int64)[:, None]) % P
            if np.any(Fp[-1]):
                raise RuntimeError('degree overflow')
            TF = np.zeros_like(Fp)
            TF[1:] = Fp[:-1]
            cand = np.concatenate([np.vstack([AV, JF]), np.vstack([CV, TF])], axis=1).T
            newv = []
            for v in cand:
                v2, p = E.reduce(v)
                if p is not None:
                    v2 = v2 * pow(int(v2[p]), P - 2, P) % P
                    E.rows[p] = v2
                    newv.append(v2)
            snap.append(dict(E.rows))
        if len(snap) != K + 1:
            raise RuntimeError('Ehat stopped growing early')
        self.ehat_dim = [len(s) for s in snap]
        # per level j: U data and F_j leads
        self.u = []          # u[j][s+1] = u_j(s), s = -1..n-1 (u_j(-1) = j+1)
        self.Urows = []      # list of (pivot, fpart) sorted by pivot
        self.leads = []
        self.Uadd = []
        for j in range(K + 1):
            rows = sorted(snap[j].items())
            # admissibility: no row with pivot in the f region (would be (0, f) with f != 0)
            if any(p >= n for p, _ in rows):
                raise RuntimeError(f'not admissible at j={j}')
            fr = [(p, r[n:n + j + 1].copy()) for p, r in rows]
            if any(np.any(r[n + j + 1:]) for p, r in rows):
                raise RuntimeError('degree > j in Ehat_j')
            self.Urows.append(fr)
            # u_j(s) for s = n-1 down to -1: rank of f-parts of rows with pivot > s
            u = [0] * (n + 1)
            Ef = Echelon(j + 1)
            added = []
            idx = len(fr) - 1
            for s in range(n - 1, -2, -1):
                while idx >= 0 and fr[idx][0] > s:
                    before = set(Ef.rows)
                    if Ef.add(fr[idx][1]):
                        pnew = (set(Ef.rows) - before).pop()
                        added.append((fr[idx][0], Ef.rows[pnew].copy()))
                    idx -= 1
                u[s + 1] = Ef.dim()
            self.Uadd.append(added)
            if u[0] != j + 1 or u[1] != j:
                raise RuntimeError(f'u_j(-1), u_j(0) wrong at j={j}: {u[0]}, {u[1]}')
            self.u.append(u)
            # F_j: echelon with column order (f, v)
            Ef2 = Echelon(ncol)
            lead = set()
            for p, r in rows:
                w = np.concatenate([r[n:], r[:n]])
                Ef2.add(w)
            for p in Ef2.rows:
                if p >= L:
                    lead.add(p - L)
            if len(Ef2.rows) - len(lead) != j + 1:
                raise RuntimeError('projection to P_j not onto')
            self.leads.append(lead)
        # stage orders
        h = [K] * n
        for s in range(n):
            for j in range(K + 1):
                if s in self.leads[j]:
                    h[s] = j - 1
                    # monotone: s in all later leads
                    for j2 in range(j, K + 1):
                        if s not in self.leads[j2]:
                            raise RuntimeError('leads not nested')
                    break
        self.h = h
        if check_stored:
            if 'orders' in d:
                st = [min(int(x), K) for x in d['orders']]
                if st[1:] != [min(x, K) for x in h[1:]]:
                    raise RuntimeError(f'orders differ from stored: {st[:20]} vs {h[:20]}')
            if 'd' in d:
                dj = [len(self.leads[j]) for j in range(K + 1)]
                if dj != list(d['d']):
                    raise RuntimeError(f'd differs from stored {dj} vs {d["d"]}')
        self.d = [len(self.leads[j]) for j in range(K + 1)]

    def uval(self, j, s):
        return self.u[j][s + 1]

    def cuts(self, j, s):
        return self.u[j][s + 1] < self.u[j][s]

    def Ubasis(self, j, s):
        """basis of U_j(s) as arrays of length j+1"""
        return [v for p, v in self.Uadd[j] if p > s]

    def level(self, k):
        """events and exact blocks at level k"""
        n, h = self.n, self.h
        ev = []
        for s in range(1, n):
            new = self.cuts(k, s)
            cut1 = self.cuts(k + 1, s)
            down = cut1 and not new
            typ = 'A' if h[s] == k else 'B' if h[s] == k + 1 else 'r' if h[s] >= k + 2 else '-'
            if new and h[s] < k:
                raise RuntimeError('new stage of order < k')
            ev.append((s, typ, new, down))
        blocks = []
        cur = []
        for (s, typ, new, down) in ev:
            if typ in 'AB' or down:
                if cur:
                    blocks.append(cur)
                cur = []
            else:
                cur.append((s, new))
        if cur:
            blocks.append(cur)
        out = []
        for run in blocks:
            newst = [s for s, nw in run if nw]
            a = run[0][0] - 1
            B = dict(k=k, a=a, first=run[0][0], last=run[-1][0], new=newst, q=len(newst))
            kap = self.uval(k + 1, a) - self.uval(k, a) - 1
            for s, _ in run:
                if self.uval(k + 1, s) - self.uval(k, s) - 1 != kap:
                    raise RuntimeError('kappa not constant on block')
            B['kappa'] = kap
            if newst:
                b = newst[-1]
                B['b'] = b
                self.block_ops(B, k, a, b)
            out.append(B)
        return ev, out

    def quotient_ops(self, k, a, b, lev_up=1):
        """dual operators on U_k(a)/U_k(b), mapped by J, t into U_(k+lev_up)(a) and read modulo U_(k+lev_up)(b) through
        the inclusion. Returns (basis f_i of U_k(a) mod U_k(b) (length k+1 arrays), MJ, Mt)."""
        Ua = self.Ubasis(k, a)
        Ub = self.Ubasis(k, b)
        q = len(Ua) - len(Ub)
        E = Echelon(k + 1)
        for r in Ub:
            E.add(r)
        f = []
        for r in Ua:
            if E.add(r):
                f.append(r)
        if len(f) != q:
            raise RuntimeError('U_k(b) not in U_k(a)')
        return f, q

    def ops_on(self, f, k, a, b, up):
        """matrices of J, t on span(f) (f in U_k-level polys of degree <= k) read in U_(up)(a)/U_(up)(b)"""
        L = up + 1
        Uub = self.Ubasis(up, b)
        Uua = self.Ubasis(up, a)
        fe = [np.concatenate([x, np.zeros(L - len(x), dtype=np.int64)]) for x in f]
        q = len(fe)
        if len(Uua) - len(Uub) != q:
            raise RuntimeError(f'dim U_{up}(a)/U_{up}(b) = {len(Uua) - len(Uub)} != {q}')
        bas = fe + Uub
        if rank_rows(bas, L) != len(bas) or rank_rows(bas + Uua, L) != len(bas):
            raise RuntimeError('f + U(b) not a basis of U(a) at the upper level')
        invs = [0] + [pow(i, P - 2, P) for i in range(1, L + 1)]
        Jf, tf = [], []
        for x in fe:
            if x[-1] and up == len(x) - 1:
                pass
            y = np.zeros(L, dtype=np.int64)
            z = np.zeros(L, dtype=np.int64)
            deg = max([i for i in range(L) if x[i]] + [0])
            if deg + 1 > up:
                raise RuntimeError('degree overflow in ops')
            for i in range(L - 1):
                if x[i]:
                    y[i + 1] = x[i] * invs[i + 1] % P
                    z[i + 1] = x[i]
            Jf.append(y)
            tf.append(z)
        XJ = solve_in_basis(bas, Jf, L)[:q]
        Xt = solve_in_basis(bas, tf, L)[:q]
        return XJ, Xt

    def block_ops(self, B, k, a, b):
        f, q = self.quotient_ops(k, a, b)
        if q != B['q']:
            raise RuntimeError(f'dim U_k(a)/U_k(b) = {q} != number of new stages {B["q"]}')
        MJ, Mt = self.ops_on(f, k, a, b, k + 1)
        if np.any(matmul_small(MJ, MJ)):
            raise RuntimeError('J*^2 != 0')
        if np.any((matmul_small(MJ, Mt) - matmul_small(Mt, MJ)) % P):
            raise RuntimeError('J*, t* do not commute')
        nodes_new = [self.c[s] for s in B['new']]
        mult = {}
        for x in nodes_new:
            mult[x] = mult.get(x, 0) + 1
        tot = 0
        rk = {}
        I = np.eye(q, dtype=np.int64)
        for cv, m in mult.items():
            N = nullspace((Mt - cv * I) % P)
            if N.shape[1] != m:
                raise RuntimeError(f'eigenspace of t* for node has dim {N.shape[1]} != multiplicity {m}')
            tot += m
            rk[cv] = matrank(matmul_small(MJ, N)) if m >= 2 else (0 if not np.any(matmul_small(MJ, N)) else -1)
            if rk[cv] < 0:
                raise RuntimeError('J* nonzero on 1-dim eigenspace (impossible since J*^2 = 0 and commuting)')
        if tot != q:
            raise RuntimeError('t* not diagonalizable with the nodes of the new stages')
        rank = matrank(MJ)
        if rank != sum(rk.values()):
            raise RuntimeError('rank J* != sum over eigenspaces')
        Ub1 = self.Ubasis(k + 1, b)
        e = 1 if all(int(r[1]) == 0 for r in Ub1) else 0
        dker = q - rank
        delta = B['kappa'] + e - dker
        if delta < 0:
            raise RuntimeError('dim ker sigma > kappa + e')
        pairs = sum(m // 2 for m in mult.values())
        if q > B['kappa'] + e + pairs:
            raise RuntimeError('Lemma D fails')
        B.update(e=e, rank=rank, dker=dker, delta=delta, excess=q - B['kappa'] - e, rk=rk, mult=mult, pairs=pairs,
                 MJ=MJ, Mt=Mt)
