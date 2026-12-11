"""stored_methods.py (check B of dirk/order18_30/NOTES.md). Own code; does not import the note's scripts.

For every stored DIRK tableau in realization/dirk/*/methods/*.txt:
 (1) a_11, c_1 (c = A1), whether the first row of A is literally zero (all stored entries of row 1 are 0);
 (2) origin rows u (uA = 0, uC = 0) and origin columns x (Ax = 0, Cx = x): dimensions, and whether the origin row
     space is exactly <e_1> (literal zero row) and the column space exactly <e_n>;
 (3) the caterpillar residuals b x - <f> over the generated pairs (x, f) of words of length <= p-1 (the linear order);
 (4) d_k = dim F_k, k = 1..min(10, p//2 + 1), at both ends: S_k = span{(w eta, w(J,t)1): |w| <= k} (pairs), built as
     S_k = S_(k-1) + A^ S_(k-1) + C^ S_(k-1) with A^ = (A, J), C^ = (C, t); d_k = dim S_k - (k+1). The other end:
     the reflected tableau (Pi A^T Pi, Pi (I-C) Pi, eta = Pi b^T). Ranks are numerical (mpmath, Gram-Schmidt with
     reorthogonalization); the log gives, for every level, the smallest residual kept and the largest one discarded.
Usage: python3 stored_methods.py [DPS] files...      [N]
"""
import sys, re, os
import mpmath as mp

def load(fn):
    A = {}; b = {}; n = 0
    for line in open(fn):
        s = line.split()
        if not s or s[0].startswith('#'): continue
        if s[0] == 'a': i, j = int(s[1]), int(s[2]); A[(i, j)] = s[3]; n = max(n, i)
        elif s[0] == 'b': b[int(s[1])] = s[2]; n = max(n, int(s[1]))
    Am = mp.zeros(n, n)
    for (i, j), v in A.items():
        assert j <= i, 'not lower triangular'
        Am[i-1, j-1] = mp.mpf(v)
    bm = mp.matrix([[mp.mpf(b.get(i, '0')) for i in range(1, n+1)]])
    lit_row1_zero = all(mp.mpf(v) == 0 for (i, j), v in A.items() if i == 1)
    return Am, bm, n, lit_row1_zero

def order_of(fn):
    base = os.path.basename(fn)
    m = re.search(r'_p(\d+)', base) or re.search(r'lin(\d+)_', base)
    return int(m.group(1))

def nullspace_dim(M, tol):
    """numerical nullity of M (rows x cols) via singular values of M"""
    if M.rows == 0 or M.cols == 0: return M.cols, []
    s = mp.svd_r(M, compute_uv=False)
    sv = [s[i] for i in range(len(s))]
    rank = sum(1 for v in sv if v > tol)
    return M.cols - rank, sv

def pairs_dims(A, Cd, eta, b, p, kmax, tol):
    """returns list of (k, dim S_k, d_k, min kept residual, max discarded residual) and the largest caterpillar residual"""
    n = A.rows; P = p  # polynomial coefficients t^0..t^(p-1)
    def pair(x, f): return (x, f)
    def applyA(x, f):
        y = A * x; g = [mp.mpf(0)] * P
        for j in range(P - 1): g[j+1] = f[j] / (j + 1)
        assert f[P-1] == 0
        return y, g
    def applyC(x, f):
        y = mp.matrix([Cd[i] * x[i] for i in range(n)]); g = [mp.mpf(0)] * P
        for j in range(P - 1): g[j+1] = f[j]
        assert f[P-1] == 0
        return y, g
    def vec(x, f): return [x[i] for i in range(n)] + list(f)
    def catres(x, f):   # b x - integral of f over [0,1]
        return abs(mp.fsum(b[0, i] * x[i] for i in range(n)) - mp.fsum(f[j] / (j + 1) for j in range(P)))
    basis = []   # orthonormal vectors
    def add(v):
        nv = mp.sqrt(mp.fsum(c * c for c in v))
        w = list(v)
        for _ in range(2):
            for q in basis:
                d = mp.fsum(q[i] * w[i] for i in range(len(w)))
                w = [w[i] - d * q[i] for i in range(len(w))]
        r = mp.sqrt(mp.fsum(c * c for c in w)) / nv
        if r > tol:
            nw = mp.sqrt(mp.fsum(c * c for c in w)); basis.append([c / nw for c in w]); return True, r
        return False, r
    x0 = eta; f0 = [mp.mpf(1)] + [mp.mpf(0)] * (P - 1)
    maxcat = catres(x0, f0)
    add(vec(x0, f0))
    new = [(x0, f0)]
    out = [(0, 1, 0, None, None)]
    for k in range(1, max(kmax, p - 1) + 1):
        cand = []
        for (x, f) in new: cand.append(applyA(x, f)); cand.append(applyC(x, f))
        for (x, f) in cand: maxcat = max(maxcat, catres(x, f))
        if k > kmax:
            new = cand if k < p - 1 else []
            # beyond kmax we only propagate for the caterpillar residuals; keep the candidate set small by
            # orthogonalizing (span is what matters)
            if len(new) > 2 * n:
                kept = []
                for (x, f) in new:
                    ok, r = add(vec(x, f))
                    if ok: kept.append((x, f))
                new = kept
            continue
        kept = []; minkept = None; maxdisc = mp.mpf(0)
        for (x, f) in cand:
            ok, r = add(vec(x, f))
            if ok: kept.append((x, f)); minkept = r if minkept is None else min(minkept, r)
            else: maxdisc = max(maxdisc, r)
        new = kept
        out.append((k, len(basis), len(basis) - (k + 1), minkept, maxdisc))
    return out, maxcat

def analyze(fn, dps):
    mp.mp.dps = dps
    A, b, n, lit = load(fn); p = order_of(fn)
    c = [mp.fsum(A[i, j] for j in range(n)) for i in range(n)]
    tol_node = mp.mpf(10) ** (-dps // 3)
    print('=== %s  (n = %d, p = %d)' % (fn, n, p))
    print('a_11 = %s, c_1 = %s, first row literally zero: %s; stages with c_i = 0: %s; with c_i = 1: %s; explicit stages (a_ii = 0): %d' % (
        mp.nstr(A[0, 0], 5), mp.nstr(c[0], 5), lit, [i+1 for i in range(n) if abs(c[i]) < tol_node],
        [i+1 for i in range(n) if abs(c[i] - 1) < tol_node], sum(1 for i in range(n) if abs(A[i, i]) < tol_node)))
    # origin rows: u supported on S0 = {c_i = 0}, u A = 0
    S0 = [i for i in range(n) if abs(c[i]) < tol_node]
    if S0:
        M = mp.matrix([[A[i, j] for i in S0] for j in range(n)])   # columns: u-coordinates; u A = 0 <=> M u = 0
        nd, sv = nullspace_dim(M, mp.mpf(10) ** (-dps // 3))
    else: nd, sv = 0, []
    print('origin rows (uA = 0, uC = 0): dimension %d; singular values of the system: %s' % (nd, [mp.nstr(v, 3) for v in sv]))
    S1 = [i for i in range(n) if abs(c[i] - 1) < tol_node]
    if S1:
        M = mp.matrix([[A[i, j] for j in S1] for i in range(n)])
        nd1, sv1 = nullspace_dim(M, mp.mpf(10) ** (-dps // 3))
    else: nd1, sv1 = 0, []
    print('origin columns (Ax = 0, Cx = x): dimension %d; supported on stages %s; singular values: %s' % (nd1, [i+1 for i in S1], [mp.nstr(v, 3) for v in sv1]))
    if S0:
        only_e1 = (S0 == [0]) and nd == 1 and abs(A[0, 0]) == 0
        print('origin row space = <e_1> (the literal zero first row): %s' % (nd == 1 and S0 == [0]))
    kmax = min(10, p // 2 + 1)
    eta = mp.matrix([1] * n)
    tol = mp.mpf(10) ** (-dps // 3)
    res = {}
    for side in ('left', 'right'):
        if side == 'left': AA, Cd, et, bb = A, c, eta, b
        else:
            AA = mp.matrix(n, n)
            for i in range(n):
                for j in range(n): AA[i, j] = A[n-1-j, n-1-i]
            Cd = [1 - c[n-1-i] for i in range(n)]
            et = mp.matrix([b[0, n-1-i] for i in range(n)]); bb = mp.matrix([[1] * n])
        out, maxcat = pairs_dims(AA, Cd, et, bb, p, kmax, tol)
        res[side] = {k: d for (k, dim, d, _, _) in out}
        print('%-5s end: max caterpillar residual over generated pairs (|w| <= p-1): %s' % (side, mp.nstr(maxcat, 3)))
        print('   k  dim S_k  d_k   min kept   max discarded')
        for (k, dim, d, mk, md) in out:
            if k == 0: continue
            print('  %2d  %5d  %4d   %9s  %9s' % (k, dim, d, mp.nstr(mk, 3) if mk is not None else '-', mp.nstr(md, 3)))
    print('SUMMARY %s p=%d n=%d a11=%s c1=%s row1zero=%s originrows=%d origincols=%d  d6..d9 left=%s right=%s' % (
        os.path.basename(fn), p, n, mp.nstr(A[0, 0], 3), mp.nstr(c[0], 3), lit, nd, nd1,
        [res['left'].get(k) for k in range(6, 10)], [res['right'].get(k) for k in range(6, 10)]))
    sys.stdout.flush()

if __name__ == '__main__':
    dps = int(sys.argv[1])
    for fn in sys.argv[2:]: analyze(fn, dps)
