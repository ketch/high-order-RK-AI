"""Check A of block_count, Lemma D: the operators sigma (from A) and tau (from D) on Q = Z_b/Z_a of every exact block,
computed from (A, C, eta) modulo P directly from the definitions of [S2] Section 1 (rows orthogonal to F_j), with
code written for this check (no import from the author's folder).

For each level k <= K-2 and each exact block (a, b] (no free stage, no b-stage, no down stage) with q >= 1 new stages:
  (i)   tau is upper triangular in the basis x_i = nu(w_{s_i}) (w_s = row of V_(k+1) with last stage s), diagonal = nodes
  (ii)  sigma tau = tau sigma and sigma^2 = 0; tau diagonalizable
  (iii) dim ker sigma <= kappa + e, e = dim ker(S on W_b) <= [X(b) != 0]
  (iv)  rank(sigma on G_c) <= floor(m_c/2) for every node value c; q <= kappa + e + pairs
Fail fast on any violation. --control: replace T by the plain shift (wrong action of D); the diagonal check must fail.

usage: python3 -B lemD_ops.py [--control] FILE.json ...
"""
import json
import sys
from fractions import Fraction
from collections import Counter
import numpy as np

P = 2147483579


def modp(q):
    f = Fraction(q)
    return f.numerator % P * pow(f.denominator % P, P - 2, P) % P


def rref(M):
    """Reduced row echelon form mod P. Returns (R, pivots)."""
    M = np.array(M, dtype=np.int64) % P
    if M.size == 0:
        return M.reshape(0, M.shape[1] if M.ndim == 2 else 0), []
    rows, cols = M.shape
    piv = []
    r = 0
    for c in range(cols):
        if r == rows:
            break
        nz = np.nonzero(M[r:, c])[0]
        if len(nz) == 0:
            continue
        i = r + nz[0]
        if i != r:
            M[[r, i]] = M[[i, r]]
        inv = pow(int(M[r, c]), P - 2, P)
        M[r] = (M[r] * inv) % P
        f = M[:, c].copy()
        f[r] = 0
        nzr = np.nonzero(f)[0]
        if len(nzr):
            M[nzr] = (M[nzr] - (f[nzr, None] * M[r][None, :]) % P) % P
        piv.append(c)
        r += 1
    return M[:r], piv


def rank(M):
    if len(M) == 0:
        return 0
    return len(rref(M)[1])


def nullspace(M, ncols):
    """Basis (rows) of {w : M w = 0}, M of shape (m, ncols)."""
    if len(M) == 0:
        return np.eye(ncols, dtype=np.int64)
    R, piv = rref(M)
    free = [c for c in range(ncols) if c not in piv]
    out = []
    for f in free:
        v = np.zeros(ncols, dtype=np.int64)
        v[f] = 1
        for i, pc in enumerate(piv):
            v[pc] = (-R[i, f]) % P
        out.append(v)
    return np.array(out, dtype=np.int64).reshape(len(out), ncols)


def solve_coords(basis_rows, v):
    """Coordinates of v in the span of basis_rows (independent); None if v is not in the span."""
    B = np.array(basis_rows, dtype=np.int64)
    m = len(B)
    M = np.hstack([B.T % P, np.array(v, dtype=np.int64).reshape(-1, 1) % P])
    R, piv = rref(M)
    if m in piv:
        return None
    if piv != list(range(m)):
        raise RuntimeError("basis not independent")
    return R[:m, m].copy()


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
            raise ValueError('number field')
        A = np.array([[modp(x) for x in row] for row in d['A']], dtype=np.int64)
        c = np.array([modp(x) for x in d['c']], dtype=np.int64)
        eta = np.array([modp(x) for x in d['eta']], dtype=np.int64)
    return K, A, c, eta


def matvec(A, v):
    return np.array([int(x) % P for x in A.astype(object).dot(v.astype(object))], dtype=np.int64)


def F_spaces(A, c, eta, K):
    """F[j] = basis (rows) of the columns of E_j whose polynomial is 0, j = 0..K."""
    n = len(eta)
    L = K + 1
    inv = [0] + [pow(i, P - 2, P) for i in range(1, L + 1)]
    start = np.zeros(n + L, dtype=np.int64)
    start[:n] = eta
    start[n] = 1
    cur = rref(start[None, :])[0]
    F = []
    for j in range(K + 1):
        if j > 0:
            gens = [cur]
            for v in cur:
                col, pol = v[:n], v[n:]
                Jp = np.zeros(L, dtype=np.int64)
                Jp[1:] = (pol[:-1] * np.array(inv[1:L], dtype=np.int64)) % P
                if pol[-1]:
                    raise RuntimeError("degree overflow")
                tp = np.zeros(L, dtype=np.int64)
                tp[1:] = pol[:-1]
                gens.append(np.concatenate([matvec(A, col), Jp])[None, :])
                gens.append(np.concatenate([(c * col) % P, tp])[None, :])
            cur = rref(np.vstack(gens))[0]
        # polynomial coordinates first
        Bp = np.hstack([cur[:, n:], cur[:, :n]])
        R, piv = rref(Bp)
        Fr = np.array([R[i, L:] for i, pc in enumerate(piv) if pc >= L], dtype=np.int64).reshape(-1, n)
        if len(Fr) and np.any(Fr[:, 0] % P):
            raise RuntimeError("a column of F_j is nonzero at stage 0")
        F.append(Fr)
        # admissibility: polynomials of E_j span P_j
        if rank(cur[:, n:n + j + 1]) != j + 1:
            raise RuntimeError(f"level {j}: polynomials do not span P_j")
    return F


def V_space(Fj, n):
    """Rows w with w_0 = 0 orthogonal to F_j, in echelon form by last stage. Returns dict last_stage -> row."""
    M = Fj[:, 1:] if len(Fj) else np.zeros((0, n - 1), dtype=np.int64)
    N = nullspace(M, n - 1)
    # echelon from the right: reverse coordinates, rref, reverse back
    R, piv = rref(N[:, ::-1])
    rows = {}
    for i, pc in enumerate(piv):
        w = np.zeros(n, dtype=np.int64)
        w[1:] = R[i, ::-1]
        last = n - 1 - pc
        rows[last] = w
    return rows


def analyze(path, control=False):
    K, A, c, eta = load(path)
    n = len(eta)
    F = F_spaces(A, c, eta, K)
    V = [V_space(F[j], n) for j in range(K + 1)]
    # moment columns M_i = C^i eta / i!, i = 0..K
    Mcols = [eta.copy()]
    for i in range(1, K + 1):
        Mcols.append((c * Mcols[-1] % P) * pow(i, P - 2, P) % P)
    Mmat = np.array(Mcols, dtype=np.int64)  # (K+1) x n

    def nu(w, m):
        """(nu_1..nu_m)(w)."""
        return matvec(Mmat[1:m + 1], w)

    stats = Counter()
    records = []
    for k in range(1, K - 1):
        Lk, Lk1, Lk2 = set(V[k]), set(V[k + 1]), set(V[k + 2])
        if not Lk1 <= Lk or not Lk2 <= Lk1:
            raise RuntimeError("last stages not nested")
        free = Lk - Lk1
        bst = Lk1 - Lk2
        # incremental Z, W
        Zb, Wb = [], []        # bases (lists of vectors)
        zdim, wdim, vdim = [0], [0], [0]   # after stage s (index s), stage 0 has no rows (w_0 = 0)
        new, down = set(), set()
        Zbasis_upto, Wbasis_upto = {0: []}, {0: []}
        for s in range(1, n):
            zg = wg = False
            if s in V[k]:
                v = nu(V[k][s], k)
                if rank(np.array(Zb + [v])) > len(Zb):
                    Zb.append(v)
                    zg = True
            if s in V[k + 1]:
                v = nu(V[k + 1][s], k + 1)
                if rank(np.array(Wb + [v])) > len(Wb):
                    Wb.append(v)
                    wg = True
            if zg:
                new.add(s)
                if s not in free and not wg:
                    raise RuntimeError("non-free stage: Z grows but W does not")
            if wg and not zg:
                down.add(s)
            Zbasis_upto[s] = list(Zb)
            Wbasis_upto[s] = list(Wb)
            vdim.append(vdim[-1] + (1 if s in V[k] else 0))
            zdim.append(len(Zb))
            wdim.append(len(Wb))
        if len(Zb) != k:
            raise RuntimeError(f"level {k}: {len(Zb)} new stages, not k")
        sep = free | bst | down
        s = 1
        while s < n:
            if s in sep:
                s += 1
                continue
            a = s - 1
            b = s
            while b + 1 < n and (b + 1) not in sep:
                b += 1
            s = b + 1
            blk_new = sorted(x for x in range(a + 1, b + 1) if x in new)
            q = len(blk_new)
            kap_a = zdim[a] - wdim[a]
            kap_b = zdim[b] - wdim[b]
            if kap_a != kap_b:
                raise RuntimeError("kappa changes inside an exact block")
            Xb = (vdim[b] - zdim[b]) > 0
            Wbb = Wbasis_upto[b]
            e = 0
            if Wbb:
                e1 = np.zeros(k + 1, dtype=np.int64)
                e1[0] = 1
                e = 1 if rank(np.array(Wbb + [e1])) == len(Wbb) else 0
            if e > int(Xb):
                raise RuntimeError("e = 1 with X(b) = 0")
            stats['blocks'] += 1
            if q == 0:
                continue
            Za = Zbasis_upto[a]
            xs = []
            for st in blk_new:
                if st not in V[k + 1]:
                    raise RuntimeError("new non-free stage without a row of V_(k+1)")
                xs.append(nu(V[k + 1][st], k + 1))
            ys = [x[:k].copy() for x in xs]
            basis = Za + ys
            if rank(np.array(basis)) != len(basis):
                raise RuntimeError("Q basis dependent")

            def coords(v):
                co = solve_coords(basis, v)
                if co is None:
                    raise RuntimeError("image not in Z_b")
                return co[len(Za):]

            def Smap(x):
                return x[1:k + 1].copy()

            def Tmap(x):
                if control:
                    return x[1:k + 1].copy()
                return (x[1:k + 1] * np.arange(2, k + 2, dtype=np.int64)) % P

            # well-definedness on W_a
            for x in Wbasis_upto[a]:
                for img in (Smap(x), Tmap(x)):
                    if len(Za) == 0:
                        if np.any(img % P):
                            raise RuntimeError("W_a not mapped into Z_a")
                    elif solve_coords(Za, img) is None:
                        raise RuntimeError("W_a not mapped into Z_a")
            sig = np.array([coords(Smap(x)) for x in xs], dtype=np.int64).T % P
            tau = np.array([coords(Tmap(x)) for x in xs], dtype=np.int64).T % P
            nodes = [int(c[st]) for st in blk_new]
            # (i) triangular with nodes on the diagonal
            for i in range(q):
                for j in range(q):
                    if i > j and tau[i, j] % P:
                        raise RuntimeError(f"tau not upper triangular: {path} k={k} block {blk_new}")
                if tau[i, i] % P != nodes[i] % P:
                    raise RuntimeError(f"diagonal of tau != node: {path} k={k} stage {blk_new[i]} "
                                       f"tau={tau[i, i]} node={nodes[i]}")
            # (ii)
            mm = lambda X, Y: np.array((X.astype(object).dot(Y.astype(object))) % P, dtype=np.int64)
            if np.any((mm(sig, tau) - mm(tau, sig)) % P):
                raise RuntimeError("sigma and tau do not commute")
            if np.any(mm(sig, sig) % P):
                raise RuntimeError("sigma^2 != 0")
            mult = Counter(nodes)
            I = np.eye(q, dtype=np.int64)
            rk_sum = 0
            for cv, m in mult.items():
                Tc = (tau - cv * I) % P
                Gc = nullspace(Tc, q)          # eigenspace (columns as rows)
                if len(Gc) != m:
                    raise RuntimeError("tau not diagonalizable (eigenspace dim != multiplicity)")
                img = mm(sig, Gc.T).T if len(Gc) else Gc
                r = rank(img)
                if r > m // 2:
                    raise RuntimeError("rank(sigma|G_c) > floor(m_c/2)")
                rk_sum += r
            rk = rank(sig.T) if q else 0
            if rk != rk_sum:
                raise RuntimeError("rank sigma != sum over eigenspaces")
            dker = q - rk
            if dker > kap_a + e:
                raise RuntimeError(f"dim ker sigma = {dker} > kappa + e = {kap_a + e}")
            pairs = sum(m // 2 for m in mult.values())
            if q > kap_a + e + pairs:
                raise RuntimeError("Lemma D violated")
            stats['blocks_q>=1'] += 1
            stats[('maxq', kap_a)] = max(stats[('maxq', kap_a)], q)
            if kap_a >= 2 and q >= 2 * kap_a - 1:
                stats['q>=2kappa-1 (kappa>=2)'] += 1
            if q > kap_a + 1:
                raise RuntimeError('q > kappa + 1')
            stats['with_pair'] += pairs > 0
            stats['rank_sigma>0'] += rk > 0
            stats['excess'] += q > kap_a + e
            stats['dker=kappa+e'] += dker == kap_a + e
            stats['Lemma D attained'] += q == kap_a + e + pairs
            if rk > 0 or q > kap_a + e:
                records.append((k, a, b, q, kap_a, e, pairs, rk, dker))
    return stats, records


if __name__ == '__main__':
    args = sys.argv[1:]
    control = False
    if args and args[0] == '--control':
        control = True
        args = args[1:]
    tot = Counter()
    for f in args:
        try:
            st, rec = analyze(f, control)
        except ValueError as ex:
            print(f"# {f}: skipped ({ex})")
            continue
        for key, v in st.items():
            tot[key] = max(tot[key], v) if isinstance(key, tuple) else tot[key] + v
        print(f"{f.split('/')[-1]}: {dict(st)}")
        for r in rec:
            print("   rank sigma > 0 or excess: (k, a, b, q, kappa, e, pairs, rank sigma, dim ker):", r)
        sys.stdout.flush()
    print("TOTAL", {k: v for k, v in tot.items() if not isinstance(k, tuple)})
    print("largest q per kappa:", sorted((k[1], v) for k, v in tot.items() if isinstance(k, tuple)))
