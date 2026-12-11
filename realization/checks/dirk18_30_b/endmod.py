"""endmod.py (check B of dirk/order18_30/NOTES.md, Section 4). Own code, written from the definitions; it does not
import or copy the note's programs (open_k.cpp, modtools.py, addstage.py, ustruct.py, vnodes.py).

Type-O ends over F_P built stage by stage. Stage 1: a_11 = c_1 = 0. eta = column of ones (generic ends: a diagonal
change of basis makes eta = 1 whenever all eta_i != 0). A *word* is a product of letters A, C applied to eta; its
polynomial is the same word in J (integration from 0) and t applied to 1. F_j = vectors of combinations of words of
length <= j whose polynomial is 0. The *order* of stage m = the largest j with m not a pivot of F_j (m is a pivot of F_j
iff some x in F_j vanishes on the stages 1..m-1 and x_m != 0). For a new stage m with (a_mm, c_m) fixed, the entry at m
of every word is an affine function of u = (a_m1..a_m,m-1) (by recursion over the word), so "order >= j" is an affine
linear system in u: for every combination z of words of length <= j with polynomial 0 and vanishing on 1..m-1, the
entry at m of z is 0.  All of this is checked again on the finished tableau by recomputing F_j from scratch
(function dims_from_scratch), so the builder and the checker share only the word arrays.
A truncated end is accepted only if the words span all its stages (otherwise it is reducible).
"""
import numpy as np, sys, json, random, time

LMAX = 9

class Field:
    def __init__(self, P):
        self.P = P
        self.inv = [0] + [pow(i, P - 2, P) for i in range(1, P)]

def rref(M, P, inv):
    """row reduce M (int array) mod P; returns (R, pivcols)"""
    M = M.copy() % P; rows, cols = M.shape; piv = []; r = 0
    for cc in range(cols):
        if r == rows: break
        nz = np.nonzero(M[r:, cc])[0]
        if len(nz) == 0: continue
        i = r + nz[0]
        if i != r: M[[r, i]] = M[[i, r]]
        M[r] = (M[r] * inv[int(M[r, cc])]) % P
        f = M[:, cc].copy(); f[r] = 0
        nzr = np.nonzero(f)[0]
        if len(nzr): M[nzr] = (M[nzr] - np.outer(f[nzr], M[r])) % P
        piv.append(cc); r += 1
    return M[:r], piv

def kernel(M, P, inv):
    """basis of {z: M z = 0} as columns (cols x dim)"""
    R, piv = rref(M, P, inv); cols = M.shape[1]
    free = [c for c in range(cols) if c not in set(piv)]
    K = np.zeros((cols, len(free)), dtype=np.int64)
    for t, f in enumerate(free):
        K[f, t] = 1
        for i, pc in enumerate(piv): K[pc, t] = (-R[i, f]) % P
    return K

def rank(M, P, inv):
    if M.size == 0: return 0
    return len(rref(M, P, inv)[1])

def solve_affine(G, P, inv, rng):
    """find u with u . G[:-1] + G[-1] = 0 (G: (n+1) x q). Returns random solution or None, and solution dimension"""
    n = G.shape[0] - 1
    Aug = np.concatenate([G[:-1].T, (-G[-1])[:, None]], axis=1) % P   # q x (n+1)
    R, piv = rref(Aug, P, inv)
    if n in piv: return None, -1
    free = [c for c in range(n) if c not in set(piv)]
    u = np.zeros(n, dtype=np.int64)
    for f in free: u[f] = rng.randrange(P)
    for i in range(len(piv) - 1, -1, -1):
        pc = piv[i]; s = R[i, n] - int(np.dot(R[i, pc+1:n], u[pc+1:n]) % P)
        u[pc] = s % P
    return u, len(free)

class Words:
    """all words of length <= LMAX: per level, parent index and letter (0 = A, 1 = C); polynomials mod P"""
    def __init__(self, F):
        P = F.P
        self.par = [np.array([-1])]; self.let = [np.array([-1])]
        self.poly = [np.zeros((1, LMAX + 1), dtype=np.int64)]; self.poly[0][0, 0] = 1
        for l in range(1, LMAX + 1):
            n_prev = len(self.par[l - 1])
            par = np.concatenate([np.arange(n_prev), np.arange(n_prev)]); let = np.concatenate([np.zeros(n_prev, int), np.ones(n_prev, int)])
            pp = self.poly[l - 1][par]
            new = np.zeros_like(pp)
            for i in range(LMAX):
                new[let == 0, i + 1] = pp[let == 0, i] * F.inv[(i + 1) % P] % P
                new[let == 1, i + 1] = pp[let == 1, i]
            self.par.append(par); self.let.append(let); self.poly.append(new % P)
        self.count = [len(x) for x in self.par]

class End:
    def __init__(self, F, W):
        self.F = F; self.W = W; P = F.P
        self.A = np.zeros((1, 1), dtype=np.int64); self.c = np.zeros(1, dtype=np.int64)
        self.E = [np.zeros((W.count[l], 1), dtype=np.int64) for l in range(LMAX + 1)]
        self.E[0][0, 0] = 1
        self.orders = [None]
    @property
    def n(self): return self.A.shape[0]
    def copy(self):
        e = End.__new__(End); e.F = self.F; e.W = self.W
        e.A = self.A.copy(); e.c = self.c.copy(); e.E = [x.copy() for x in self.E]; e.orders = list(self.orders); return e
    def forms(self, ka, y):
        """affine forms (coefficients of u_1..u_n, constant) of the entries at the new stage, per level"""
        P = self.F.P; n = self.n; out = []
        f0 = np.zeros((1, n + 1), dtype=np.int64); f0[0, n] = 1; out.append(f0)
        for l in range(1, LMAX + 1):
            par = self.W.par[l]; let = self.W.let[l]; fp = out[l - 1][par]
            f = np.where(let[:, None] == 0, np.concatenate([self.E[l - 1][par], np.zeros((len(par), 1), dtype=np.int64)], axis=1) + ka * fp, y * fp) % P
            out.append(f)
        return out
    def kernel_j(self, j, upto=None):
        """kernel of [stage entries; polynomial] over the words of length <= j (stages 1..upto)"""
        P = self.F.P; inv = self.F.inv
        m = self.n if upto is None else upto
        Ej = np.concatenate([self.E[l][:, :m] for l in range(j + 1)], axis=0)
        Pj = np.concatenate([self.W.poly[l] for l in range(j + 1)], axis=0)
        M = np.concatenate([Ej.T, Pj.T], axis=0)
        return kernel(M, P, inv)
    def add_stage(self, ka, y, u):
        P = self.F.P; n = self.n
        fm = self.forms(ka, y); uu = np.concatenate([u, [1]])
        A = np.zeros((n + 1, n + 1), dtype=np.int64); A[:n, :n] = self.A; A[n, :n] = u; A[n, n] = ka
        self.A = A; self.c = np.concatenate([self.c, [y]])
        for l in range(LMAX + 1):
            col = (fm[l] @ uu) % P
            self.E[l] = np.concatenate([self.E[l], col[:, None]], axis=1)
    def spans(self):
        """dimension of the span of all words (any length) applied to eta: Krylov closure under A and C"""
        P = self.F.P; inv = self.F.inv; n = self.n
        basis = np.zeros((0, n), dtype=np.int64); frontier = [np.ones(n, dtype=np.int64)]
        while frontier:
            cand = np.array(frontier) % P
            Mx = np.concatenate([basis, cand], axis=0)
            R, piv = rref(Mx, P, inv)
            if len(piv) == basis.shape[0]: break
            newb = R
            # new directions: apply A and C to the new basis
            frontier = []
            for v in newb:
                frontier.append((self.A @ v) % P); frontier.append((self.c * v) % P)
            basis = newb
            if basis.shape[0] == n: break
        return basis.shape[0]

def dims_from_scratch(e, kmax=LMAX, upto=None):
    """d_k and pivots of F_k (k = 1..kmax) on the stages 1..upto, from the definition (kernel of the polynomial map)"""
    F = e.F; P = F.P; inv = F.inv; m = e.n if upto is None else upto
    out = {}
    for k in range(1, kmax + 1):
        Ej = np.concatenate([e.E[l][:, :m] for l in range(k + 1)], axis=0)
        Pj = np.concatenate([e.W.poly[l] for l in range(k + 1)], axis=0)
        Kp = kernel(Pj.T, P, inv)                       # combinations with polynomial 0
        X = (Ej.T.astype(float) @ Kp.astype(float)) % P   # columns: elements of F_k (exact: entries < P, sums < 2^53)
        X = X.astype(np.int64)
        # pivots: echelon form of the columns as rows, ordered by first nonzero position
        R, piv = rref(X.T, P, inv)
        out[k] = sorted(piv)  # pivot positions (0-based stage indices) of F_k
    return out

def stage_orders(pivs, m):
    """order of stage i (0-based, i >= 1): largest k with i not a pivot of F_k (capped at LMAX)"""
    o = []
    for i in range(1, m):
        k = 0
        while k + 1 <= LMAX and i not in pivs[k + 1]: k += 1
        o.append(k)
    return o

def keep_vector(e, k, g):
    """formal combination z of the words of length <= k with polynomial g (coefficients of t^0..t^LMAX) whose vector
    vanishes on all stages of e; None if there is none (g is not in U_k of e)"""
    P = e.F.P; inv = e.F.inv; m = e.n
    Ej = np.concatenate([e.E[l][:, :m] for l in range(k + 1)], axis=0)
    Pj = np.concatenate([e.W.poly[l] for l in range(k + 1)], axis=0)
    M = np.concatenate([Ej.T, Pj.T], axis=0)
    rhs = np.concatenate([np.zeros(m, dtype=np.int64), np.array(g, dtype=np.int64) % P])
    R, piv = rref(np.concatenate([M, rhs[:, None]], axis=1), P, inv)
    ncol = M.shape[1]
    if ncol in piv: return None
    z = np.zeros(ncol, dtype=np.int64)
    for i, pc in enumerate(piv): z[pc] = R[i, ncol]
    return z

def try_stage(e, target, rng, pairs=None, exact=True, diag0=False, need_span=True, Kcache=None, filt=None, keep=None):
    """try (a_mm, c_m) pairs in random order; returns (ka, y, u) or None"""
    F = e.F; P = F.P
    Kt = e.kernel_j(target)
    Kn = e.kernel_j(target + 1) if (exact and target + 1 <= LMAX) else None
    kz = []
    for (k, g) in (keep or []):
        z = keep_vector(e, k, g)
        if z is None: return None, None
        kz.append((k, z))
    if pairs is None:
        pairs = [(a, y) for a in range(P) for y in range(P)]
        if diag0: pairs = [(0, y) for y in range(P)]
        rng.shuffle(pairs)
    for (ka, y) in pairs:
        fm = e.forms(ka, y)
        Ft = np.concatenate(fm[:target + 1], axis=0)
        G = np.round(Ft.T.astype(float) @ Kt.astype(float)).astype(np.int64) % P
        for (k, z) in kz:
            h = np.round(np.concatenate(fm[:k + 1]).T.astype(float) @ z.astype(float)).astype(np.int64) % P
            G = np.concatenate([G, h[:, None]], axis=1)
        u, dim = solve_affine(G, P, F.inv, rng)
        if u is None: continue
        uu = np.concatenate([u, [1]])
        if Kn is not None:
            Fn = np.concatenate(fm[:target + 2], axis=0)
            Gn = np.round(Fn.T.astype(float) @ Kn.astype(float)).astype(np.int64) % P
            if not np.any((uu @ Gn) % P): continue        # order >= target+1: not exact
        e2 = e.copy(); e2.add_stage(ka, y, u)
        if need_span and e2.spans() < e2.n: continue
        if filt is not None and not filt(e2): continue
        return e2, (ka, y, dim)
    return None, None

def build(P, orders, seed, tlimit, diag0=False, maxback=10**9, filt=None, tries=4, keep_fn=None):
    """random depth-first construction of one end with the prescribed orders at stages 2..; 'orders' entries are the
    exact order, or -k for 'order >= k'. Each prefix is extended at most 'tries' times (each try: the pairs in a new
    random order, first success taken); the root is retried until the time limit."""
    F = Field(P); W = Words(F); rng = random.Random(seed)
    root = End(F, W); root.tries = 0
    stack = [root]; t0 = time.time(); deepest = 0
    while len(stack) - 1 < len(orders):
        if time.time() - t0 > tlimit: return None, deepest
        e = stack[-1]; i = len(stack) - 1
        o = orders[i]; target = abs(o); exact = o > 0
        e.tries += 1
        if e.tries > tries and len(stack) > 1:
            stack.pop(); continue
        e2, info = try_stage(e, target, rng, exact=exact, diag0=diag0, filt=filt, keep=(keep_fn(e) if keep_fn else None))
        if e2 is None: continue
        e2.orders = e.orders + [o]; e2.tries = 0
        stack.append(e2); deepest = max(deepest, len(stack) - 1)
    return stack[-1], deepest

def save(e, fn, extra=None):
    d = {'P': e.F.P, 'A': e.A.tolist(), 'c': e.c.tolist()}
    if extra: d.update(extra)
    with open(fn, 'a') as f: f.write(json.dumps(d) + '\n')

def load_end(d):
    F = Field(d['P']); W = Words(F); e = End(F, W)
    A = np.array(d['A'], dtype=np.int64); c = np.array(d['c'], dtype=np.int64)
    for m in range(1, A.shape[0]): e.add_stage(int(A[m, m]), int(c[m]), A[m, :m].copy())
    return e
