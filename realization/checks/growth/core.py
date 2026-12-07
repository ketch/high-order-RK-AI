"""Exact (mod P) and high-precision (mpmath) computation of the spaces F_k, written from the definitions in short_proofs.tex.

Vectors are stored as rows of matrices.  A field object supplies arrays and an echelon form whose pivots are the first nonzero
entries in stage order.  Nothing here uses code of the author of the proof.
"""
import numpy as np, mpmath as mp


class Mod:
    def __init__(s, P):
        assert P < 2**26
        s.P = P; s.name = f'F_{P}'
    def arr(s, M): return np.array(M, dtype=np.int64) % s.P
    def mul(s, X, Y): return (X @ Y) % s.P
    def red(s, X): return X % s.P
    def inv(s, a): return pow(int(a), -1, s.P)
    def iszero(s, X): return not np.any(X % s.P)
    def eq(s, a, b): return (int(a)-int(b)) % s.P == 0
    def ech(s, M):
        M = M.copy() % s.P; r = 0; piv = []
        for j in range(M.shape[1]):
            if r == M.shape[0]: break
            nz = np.nonzero(M[r:, j])[0]
            if len(nz) == 0: continue
            i = r + nz[0]
            if i != r: M[[r, i]] = M[[i, r]]
            M[r] = M[r]*s.inv(M[r, j]) % s.P
            f = M[:, j].copy(); f[r] = 0
            idx = np.nonzero(f)[0]
            if len(idx): M[idx] = (M[idx] - f[idx, None]*M[r][None, :]) % s.P
            piv.append(j); r += 1
        return M[:r], piv


class Real:
    """mpmath numbers; entries below tol (relative to row scale 1) count as zero; the gap is recorded."""
    def __init__(s, dps, tol):
        mp.mp.dps = dps; s.tol = mp.mpf(tol); s.big0 = mp.mpf(0); s.small1 = mp.inf; s.name = f'real, {dps} digits'
    def arr(s, M):
        M = np.array(M, dtype=object)
        return np.vectorize(mp.mpf, otypes=[object])(M) if M.size else M
    def mul(s, X, Y): return X.dot(Y)
    def red(s, X): return X
    def inv(s, a): return mp.mpf(1)/a
    def iszero(s, X): return X.size == 0 or max(abs(t) for t in X.ravel()) < s.tol
    def eq(s, a, b): return abs(a-b) < s.tol
    def ech(s, M):
        M = M.copy(); r = 0; piv = []
        for i in range(M.shape[0]):
            m = max(abs(t) for t in M[i])
            if m > s.tol: M[i] = M[i]/m
        for j in range(M.shape[1]):
            if r == M.shape[0]: break
            i = max(range(r, M.shape[0]), key=lambda i: abs(M[i, j])); v = abs(M[i, j])
            if v < s.tol:
                s.big0 = max(s.big0, v)
                for i in range(r, M.shape[0]): M[i, j] = mp.mpf(0)
                continue
            s.small1 = min(s.small1, v)
            if i != r: M[[r, i]] = M[[i, r]]
            M[r] = M[r]/M[r, j]
            for i in range(M.shape[0]):
                if i != r and M[i, j] != 0: M[i] = M[i] - M[i, j]*M[r]
            piv.append(j); r += 1
        return M[:r], piv


def diag(K, c):
    n = len(c); D = K.arr([[0]*n for _ in range(n)])
    for i in range(n): D[i, i] = c[i]
    return D

def nullspace(K, M):
    """basis (rows) of {v : M v = 0}"""
    n = M.shape[1]; R, piv = K.ech(M); free = [j for j in range(n) if j not in piv]
    N = K.arr([[0]*n for _ in range(len(free))]) if free else K.arr(np.zeros((0, n), dtype=int))
    for a, j in enumerate(free):
        N[a, j] = K.arr([1])[0]
        for i, pj in enumerate(piv): N[a, pj] = -R[i, j]
    return K.red(N)

def closure(K, A, c, z):
    B, piv = K.ech(z[None, :])
    while True:
        B2, piv2 = K.ech(np.vstack([B, K.mul(B, A.T), K.red(B*c[None, :])]))
        if len(piv2) == len(piv): return B, piv
        B, piv = B2, piv2

def flip(A, c, z, b): return A.T[::-1, ::-1].copy(), c[::-1].copy(), b[::-1].copy(), z[::-1].copy()

def reduce_columns(K, A, c, z, b):
    """restrict to the span of the columns w z, in the basis of the proof of lem:min"""
    n = len(c); U, piv = closure(K, A, c, z)
    if len(piv) == n: return A, c, z, b
    rows = []; done = []
    for i in range(n):
        if any(K.eq(c[i], l) for l in done): continue
        done.append(c[i]); mask = np.array([1 if K.eq(c[j], c[i]) else 0 for j in range(n)])
        B, pv = K.ech(K.red(U*mask[None, :]))
        rows += [(pv[t], B[t]) for t in range(len(pv))]
    rows.sort(key=lambda t: t[0]); assert len(rows) == len(piv)
    pv = [t[0] for t in rows]; Pm = np.array([t[1] for t in rows]).T
    AP = K.mul(A, Pm); Am = AP[pv, :]
    assert K.iszero(K.red(AP - K.mul(Pm, Am))) and K.iszero(K.red(K.mul(Pm, z[pv]) - z))
    assert K.iszero(np.triu(Am))
    return Am, c[pv], z[pv], K.mul(b, Pm)

def minimal(K, A, c, z, b):
    T = reduce_columns(K, A, c, z, b)
    T = flip(*reduce_columns(K, *flip(*T)))
    n = len(T[1])
    assert len(closure(K, T[0], T[1], T[2])[1]) == n and len(closure(K, *flip(*T)[:3])[1]) == n
    return T

def order_conditions(K, A, c, z, b, p):
    """b w z = int w(J,t)1 for all words of length <= p-1; returns the largest defect (mp) or asserts (mod)"""
    X = z[:, None]; coef = K.arr([1]); worst = 0      # polynomial of word = coef t^l
    for l in range(p):
        r = K.mul(b, X)
        d = K.red(r*(l+1) - coef)
        if isinstance(K, Mod): assert not d.any(), ('order condition', l)
        else: worst = max(worst, max(abs(t) for t in d))
        if l == p-1: break
        # coefficients: X (integration): /(l+1); Y (times t): same
        X = np.hstack([K.mul(A, X), K.red(c[:, None]*X)])
        coef = np.concatenate([K.red(coef*K.inv(l+1)), coef])
    return worst

def Fspaces(K, A, c, z, kmax):
    """list of (basis, pivots) of F_1..F_kmax (index k)"""
    n = len(c); F = [None, None]; Dz = z.copy(); B = K.arr(np.zeros((0, n), dtype=int)); out = [(B, [])]
    for k in range(1, kmax+1):                         # residual j=k: k A D^{k-1} z - D^k z
        res = K.red(k*K.mul(A, Dz) - c*Dz); Dz = K.red(c*Dz)
        cand = [B, K.mul(B, A.T), K.red(B*c[None, :])] if len(B) else [B]
        B, pv = K.ech(np.vstack(cand + [res[None, :]]))
        out.append((B, pv))
    return out

def end_columns(K, A, c):
    n = len(c); one = K.arr([1])[0]
    return nullspace(K, np.vstack([A, diag(K, K.red(c - one))]))

def make_end_last(K, A, c, z, b, e):
    """change of basis in the proof of lem:hsix"""
    n = len(c); j = next(i for i in range(n) if not K.eq(e[i], 0))
    T = diag(K, K.arr([1]*n)); T[:, j] = e
    # inverse of T = I + (e - e_j) e_j^T
    Ti = diag(K, K.arr([1]*n)); ei = K.inv(e[j])
    Ti[:, j] = K.red(-e*ei); Ti[j, j] = ei
    assert K.iszero(K.red(K.mul(T, Ti) - diag(K, K.arr([1]*n))))
    A = K.mul(Ti, K.mul(A, T)); z = K.mul(Ti, z); b = K.mul(b, T)
    assert K.iszero(A[:, j]) and K.iszero(np.triu(A)), 'T'
    o = [i for i in range(n) if i != j] + [j]
    return A[np.ix_(o, o)], c[o], z[o], b[o]

def check_F2(K, A, c, o, F2):
    """(F2): only u = 0 on stages > o is orthogonal to F2 with uA = 0 at stages > o and uD = la u"""
    n = len(c); done = []
    for i in range(o, n):
        if any(K.eq(c[i], l) for l in done): continue
        done.append(c[i])
        sel = [j for j in range(o, n) if K.eq(c[j], c[i])]          # support of u
        M = np.vstack([A[sel][:, o:].T, F2[:, sel]])
        if len(K.ech(M)[1]) != len(sel): return False
    return True

def check_F1(K, A, c, B):
    """(F1): no y != 0 in span(B) with Ay = 0, Dy = la y"""
    done = []
    for i in range(len(c)):
        if any(K.eq(c[i], l) for l in done): continue
        done.append(c[i])
        M = np.vstack([K.mul(A, B.T), K.red((c - c[i])[:, None]*B.T)])
        if len(K.ech(M)[1]) != len(B): return False
    return True

def analyze(K, A, c, z, b, p, label, verbose=True, f12=True):
    """reduce to a minimal realization, then test (F1),(F2),(F5), Lemma 1 and Lemma 2 for columns and for rows"""
    n0 = len(c); assert K.iszero(np.triu(A)) and K.iszero(K.red(K.mul(A, z) - c*z))
    A, c, z, b = minimal(K, A, c, z, b); n = len(c)
    assert K.iszero(K.red(K.mul(A, z) - c*z))
    worst = order_conditions(K, A, c, z, b, p)
    one = K.arr([1])[0]
    h = K.red(K.mul(b, A) - b + b*c); ends = end_columns(K, A, c)
    if K.iszero(h): rt = 'I'
    elif len(ends): rt = 'II'
    else: rt = 'III'
    if rt == 'II': Ar, cr, zr, br = make_end_last(K, A, c, z, b, ends[0])
    else: Ar, cr, zr, br = A, c, z, b
    Ar, cr, zr, _ = flip(Ar, cr, zr, br); cr = K.red(one - cr)
    res = {}
    for side, (AA, D, zz, typ) in dict(columns=(A, c, z, 'I'), rows=(Ar, cr, zr, rt)).items():
        o = 0 if typ == 'III' else 1
        F = Fspaces(K, AA, D, zz, p-1); d = [len(t[1]) for t in F]
        if o: assert all(K.iszero(t[0][:, 0]) for t in F)
        ones = []
        if f12:
            assert check_F2(K, AA, D, o, F[1 if typ == 'III' else 2][0]), 'F2'
            assert check_F1(K, AA, D, F[p-1][0]), 'F1'
        for k in range(1, p-1): assert d[k+1] > d[k], 'growth'
        for k in range(1, p-4): assert p < 7 or n - o - d[k+1] >= 3, 'F5'
        for k in range(2, p-1):
            if d[k] >= 1 and d[k+1] == d[k]+1:
                ones.append(k)
                assert F[k][1] == list(range(o, o+d[k])) and F[k+1][1] == list(range(o, o+d[k]+1)), ('LEMMA 1 VIOLATED', label, side, k)
        for k in range(5, p-4): assert d[k+1] >= d[k]+2, ('LEMMA 2 VIOLATED', label, side, k, d)
        if p >= 11:
            q = p//2
            lo = -4 if typ == 'III' else -5
            for k in range(5, q+1): assert d[k] >= 2*k+lo, 'Cor 3'
        res[side] = (typ, d[1:], ones)
    q = p//2
    if p >= 11: assert n >= (5*q-11 if p % 2 == 0 else 5*q-8), 'THEOREM VIOLATED'
    if verbose:
        print(f'{label}: p={p} stages {n0} -> minimal {n} [{K.name}]' + (f' defect {mp.nstr(worst,2)}, pivots >= {mp.nstr(K.small1,2)}, zeros <= {mp.nstr(K.big0,2)}' if isinstance(K, Real) else ''))
        for s, (t, d, ones) in res.items(): print(f'   {s:8s} type {t:3s} dim F_1.. = {d}  growth by one at k={ones}')
    return n, res
