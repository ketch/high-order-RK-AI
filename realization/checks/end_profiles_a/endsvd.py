"""Checker A, end profiles: d-sequences of both ends of a stored explicit RK method by singular values.

Written independently of realization/end_profiles/endprof.py.

start end:  E_k  = span{ w(A, C) 1 : |w| <= k }
finish end: E'_k = span{ w(A^T, C) b^T : |w| <= k }  (the rows b w(A, C), transposed)
d_k = dim - (k+1).

Two rank methods (mpmath, high precision):
 (I) incremental: E_k = E_{k-1} + A N + C N, N = new directions of E_{k-1}. The candidates A x, C x (x in an
     orthonormal basis of N) are normalized, projected (twice) onto the orthogonal complement of E_{k-1}, and the
     singular values of the projected matrix are computed (mp.svd_r). The cut is put at the largest ratio
     s_i/s_(i+1) among the positions with s_(i+1) < 1e-20 (s are relative to unit candidates). The kept s_min and
     the dropped s_max are printed, and the count with a fixed threshold 1e-40 is compared.
 (II) all words (k <= KW): every word vector w(.)v0 with |w| <= k is normalized; the eigenvalues of the Gram
     matrix sum v v^T (n x n, dps 2x) are the squared singular values of the matrix of all words. Printed: rank at
     the largest gap, and the singular values on both sides.

The cut rule: largest ratio s_(r-1)/s_r with s_r < 1e-20 and s_(r-1) > 1e-45.
(III) raw=K0: see rawwords_side; printed for k >= K0.\nOptions: zero=<rel>: set weights with |b_i| < rel*max|b| to 0 first; dead=1: remove stages that no nonzero weight
reaches through nonzero entries of A (exact zero tests after the zeroing).
Usage: python3 endsvd.py FILE P [KW] [zero=1e-50] [dead=1] [dps=150]
"""
import sys, time, os
import mpmath as mp
SHOWK = [int(x) for x in os.environ.get('SHOWK', '').split(',') if x]  # levels at which all singular values of (I) are printed

def read(fn):
    A = {}; b = {}; n = 0
    for line in open(fn):
        s = line.split()
        if not s or s[0].startswith('#'):
            continue
        if s[0] == 'a':
            i, j = int(s[1]), int(s[2]); A[(i, j)] = s[3]; n = max(n, i)
        elif s[0] == 'b':
            i = int(s[1]); b[i] = s[2]; n = max(n, i)
        else:
            raise ValueError('unknown line: ' + line[:60])
    return n, A, b

def setup(fn, zero=None, dead=False):
    n, As, bs = read(fn)
    A = [[mp.mpf(0)] * n for _ in range(n)]
    for (i, j), v in As.items():
        assert j < i, (i, j)
        A[i - 1][j - 1] = mp.mpf(v)
    b = [mp.mpf(bs.get(i + 1, '0')) for i in range(n)]
    info = []
    if zero is not None:
        bm = max(abs(x) for x in b)
        for i in range(n):
            if b[i] != 0 and abs(b[i]) < zero * bm:
                info.append('zeroed b_%d = %s' % (i + 1, mp.nstr(b[i], 3)))
                b[i] = mp.mpf(0)
    keep = list(range(n))
    if dead:
        live = [b[i] != 0 for i in range(n)]
        for i in reversed(range(n)):
            if live[i]:
                for j in range(i):
                    if A[i][j] != 0:
                        live[j] = True
        keep = [i for i in range(n) if live[i]]
        if len(keep) < n:
            info.append('dead stages removed: %s' % [i + 1 for i in range(n) if not live[i]])
    A = [[A[i][j] for j in keep] for i in keep]
    b = [b[i] for i in keep]
    m = len(keep)
    c = [mp.fsum(A[i]) for i in range(m)]
    # the node of a removed dead stage does not enter the others: c_i = sum_j a_ij over all j (also dead j)
    if dead and len(keep) < n:
        Afull = [[mp.mpf(0)] * n for _ in range(n)]
        for (i, j), v in As.items():
            Afull[i - 1][j - 1] = mp.mpf(v)
        c = [mp.fsum(Afull[i]) for i in keep]
    return m, A, b, c, info

def norm(v):
    return mp.sqrt(mp.fsum(x * x for x in v))

def dot(u, v):
    return mp.fsum(x * y for x, y in zip(u, v))

def make_ops(A, c, side):
    m = len(c)
    if side == 'start':
        def opA(v):
            return [mp.fsum(A[i][j] * v[j] for j in range(i)) for i in range(m)]
    else:
        def opA(v):
            return [mp.fsum(A[i][j] * v[i] for i in range(j + 1, m)) for j in range(m)]
    def opC(v):
        return [c[i] * v[i] for i in range(m)]
    return opA, opC

def cut_position(s):
    """r = number kept (s descending): the largest ratio s_(r-1)/s_r among the positions with s_r < 1e-20 and
    s_(r-1) > 1e-45 (so the cut is never placed inside the noise); s_r is floored at 1e-(dps-5)."""
    tiny = mp.mpf(10) ** (-mp.mp.dps + 5)
    best = None; r = len(s)
    for i in range(len(s)):
        prev = s[i - 1] if i > 0 else mp.mpf(1)
        if s[i] < mp.mpf('1e-20') and prev > mp.mpf('1e-45'):
            ratio = prev / max(s[i], tiny)
            if best is None or ratio > best:
                best = ratio; r = i
    return r

def allwords(A, c, v0, side, KW, dps2):
    m = len(c)
    out = []
    with mp.workdps(dps2):
        opA, opC = make_ops(A, c, side)
        G = [[mp.mpf(0)] * m for _ in range(m)]
        def addG(v):
            nv = norm(v); u = [x / nv for x in v]
            for i in range(m):
                ui = u[i]
                if ui == 0: continue
                Gi = G[i]
                for j in range(i, m):
                    Gi[j] += ui * u[j]
        level = [v0]; addG(v0); count = 1
        for k in range(1, KW + 1):
            nxt = []
            for v in level:
                for op in (opA, opC):
                    y = op(v)
                    if norm(y) == 0: continue
                    nxt.append(y); addG(y); count += 1
            level = nxt
            GM = mp.matrix(m, m)
            for i in range(m):
                for j in range(i, m):
                    GM[i, j] = G[i][j]; GM[j, i] = G[i][j]
            E = mp.eigsy(GM, eigvals_only=True)
            ev = sorted([max(E[i], mp.mpf(0)) for i in range(m)], reverse=True)
            s = [mp.sqrt(x) / mp.sqrt(ev[0]) for x in ev]
            r = cut_position(s)
            out.append((k, r - (k + 1), count, r, s[r - 1], s[r] if r < m else None))
    return out

def fmt(x):
    return '-' if x is None else mp.nstr(x, 2)

def main():
    fn, p = sys.argv[1], int(sys.argv[2])
    KW = 0; zero = None; dead = False; dps = 150; RAW = 0
    for a in sys.argv[3:]:
        if a.startswith('zero='): zero = mp.mpf(a[5:])
        elif a.startswith('dead='): dead = bool(int(a[5:]))
        elif a.startswith('dps='): dps = int(a[4:])
        elif a.startswith('raw='): RAW = int(a[4:])
        else: KW = int(a)
    mp.mp.dps = dps
    t0 = time.time()
    n, A, b, c, info = setup(fn, zero, dead)
    print('file %s  p=%d  stages used=%d  dps=%d  zero=%s dead=%s' % (fn.split('/')[-1], p, n, dps, zero, dead))
    for s in info: print('  ' + s)
    # D(1) residual h = bA - b(I-C), relative
    h = [mp.fsum(b[i] * A[i][j] for i in range(j + 1, n)) - b[j] * (1 - c[j]) for j in range(n)]
    print('  max|h| = max|bA - b(I-C)| = %s ; max|b| = %s ; min nonzero |b_i| = %s' % (
        fmt(max(abs(x) for x in h)), fmt(max(abs(x) for x in b)), fmt(min(abs(x) for x in b if x != 0))))
    K = p // 2
    for side, v0 in (('start', [mp.mpf(1)] * n), ('finish', list(b))):
        res = incremental_side(A, c, v0, K, side)
        ds = ' '.join(str(d) for (k, d, *_rest) in res)
        print('%-6s d_1..d_%d (I): %s' % (side, K, ds))
        for (k, d, nc, r, km, dm, r40) in res:
            adm = 'adm' if (2 * k <= p if side == 'start' else 2 * k <= p - 1) else 'adm only if h=0' if 2 * k <= p else '-'
            flag = '' if r40 == r else '  <-- threshold 1e-40 gives %d new' % r40
            print('   k=%2d d=%3d dim=%3d cand=%3d new=%2d  kept s_min=%s  dropped s_max=%s  [%s]%s' % (
                k, d, d + k + 1, nc, r, fmt(km), fmt(dm), adm, flag))
        if RAW:
            resr = rawwords_side(A, c, v0, K, side, RAW)
            print('%-6s raw-word basis (III), k = %d..%d:' % (side, RAW, K))
            for (k, d, nc, r, sk, sd, around) in resr:
                print('   k=%2d cols=%3d rank=%3d d=%3d  s_rank=%s  s_rank+1=%s   [s_(rank-3)..s_(rank+4): %s]' % (k, nc, r, d, fmt(sk), fmt(sd), around))
        if KW:
            resw = allwords(A, c, v0, side, KW, 2 * dps)
            print('%-6s all-words check (II), k <= %d:' % (side, KW))
            for (k, d, cnt, r, sk, sd) in resw:
                print('   k=%2d words=%5d rank=%3d d=%3d  s_rank=%s  s_rank+1=%s' % (k, cnt, r, d, fmt(sk), fmt(sd)))
    print('time %.1f s' % (time.time() - t0))

def rawwords_side(A, c, v0, K, side, kmin=1):
    """(III) basis of raw word vectors: at level k the matrix [kept words, A w, C w for the words kept at level k-1]
    (columns normalized, no projection, no orthonormalized directions) is decomposed by mp.svd_r; the rank is taken at
    the largest gap. The words kept are chosen greedily (largest residual against the kept ones); the choice does not
    affect the singular values. Errors are not amplified by small kept singular values, as in (I)."""
    m = len(c)
    opA, opC = make_ops(A, c, side)
    unit = lambda v: [x / norm(v) for x in v]
    W = [unit(v0)]; N = [W[0]]
    Qo = [W[0]]
    out = []
    for k in range(1, K + 1):
        cand = []
        for x in N:
            for op in (opA, opC):
                y = op(x)
                if norm(y) != 0: cand.append(unit(y))
        cols = W + cand
        if k >= kmin:
            M = mp.matrix(m, len(cols))
            for j, y in enumerate(cols):
                for t in range(m): M[t, j] = y[t]
            S = mp.svd_r(M, compute_uv=False)
            s = sorted([S[i] for i in range(len(S))], reverse=True)
            rank = cut_position(s)
        # greedy selection of new words
        res = []
        for y in cand:
            z = list(y)
            for _ in range(2):
                for q in Qo:
                    d = dot(z, q); z = [z[t] - d * q[t] for t in range(m)]
            res.append(z)
        newN = []
        target = rank - len(W) if k >= kmin else None
        while True:
            best = None
            for i, z in enumerate(res):
                if z is None: continue
                nz = norm(z)
                if best is None or nz > best[0]: best = (nz, i)
            if best is None: break
            if target is not None and len(newN) >= target: break
            if target is None and best[0] < mp.mpf('1e-30'): break
            i = best[1]; z = [t / best[0] for t in res[i]]; res[i] = None
            newN.append(cand[i]); Qo.append(z)
            for j2, z2 in enumerate(res):
                if z2 is None: continue
                d = dot(z2, z); res[j2] = [z2[t] - d * z[t] for t in range(m)]
        W += newN; N = newN
        if k >= kmin:
            r = rank
            out.append((k, r - (k + 1), len(cols), r, s[r - 1], s[r] if r < len(s) else None,
                        ' '.join(mp.nstr(x, 2) for x in s[max(0, r - 4):r + 4])))
    return out

def incremental_side(A, c, v0, K, side):
    m = len(c)
    opA, opC = make_ops(A, c, side)
    nv = norm(v0)
    Q = [[x / nv for x in v0]]; N = [Q[0]]
    out = []
    for k in range(1, K + 1):
        cand = []
        for x in N:
            for op in (opA, opC):
                y = op(x); ny = norm(y)
                if ny == 0:
                    continue
                cand.append([t / ny for t in y])
        proj = []
        for y in cand:
            for _ in range(2):
                for q in Q:
                    d = dot(y, q); y = [y[t] - d * q[t] for t in range(m)]
            proj.append(y)
        if not proj:
            out.append((k, len(Q) - (k + 1), 0, 0, None, None, 0)); N = []; continue
        M = mp.matrix(m, len(proj))
        for jj, y in enumerate(proj):
            for t in range(m):
                M[t, jj] = y[t]
        U, S, V = mp.svd_r(M, full_matrices=False, compute_uv=True)
        s = sorted([S[i] for i in range(len(S))], reverse=True)
        order = sorted(range(len(S)), key=lambda i: -S[i])
        r = cut_position(s)
        r40 = sum(1 for x in s if x > mp.mpf('1e-40'))
        if k in SHOWK: print('   %s k=%d all singular values: %s' % (side, k, ' '.join(mp.nstr(x, 2) for x in s)))
        N = [[U[t, order[i]] for t in range(m)] for i in range(r)]
        Q.extend(N)
        out.append((k, len(Q) - (k + 1), len(cand), r, s[r - 1] if r > 0 else None, s[r] if r < len(s) else None, r40))
    return out

if __name__ == '__main__':
    main()
