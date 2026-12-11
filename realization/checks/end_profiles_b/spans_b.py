# Checker B (2026-12-11): d-sequences of the start and finish ends of a tableau, by SVD, with the
# polynomial of every column carried along (admissibility test), and the dual bound through the rows.
#
# Usage: python spans_b.py METHOD_FILE ORDER DPS TAU [KMAX_START_DUAL]
#
# Ends (all words of length <= k):
#   start  E_k  = span{ w(A, C) e },   polynomial w(J, t) 1,   J p = int_0^t p
#   finish E'_k = span{ w(A^T, C) b }, polynomial w(J*, t) 1,  J* p = int_t^1 p
# (u^T w(A^T,C) b = int_0^1 [w(J*,t)1] g dt for u = w''(A,C)e with polynomial g, if |w|+|w''| <= p-1.)
#
# Level by level: candidates X = [L1 Q, L2 Q] (columns scaled to norm 1), projected twice on the
# orthogonal complement of the current orthonormal basis Q of E_(k-1); SVD of X; a singular value
# above TAU is a new direction.  Reported: smallest kept and largest rejected singular value.
# Admissibility (unique polynomials): for every rejected right singular vector w the polynomial
# combination P_X w must vanish; reported: max ||P_X w|| / max(1, ||P_X||) over the level.
#
# Dual (row) bound for the finish end: every u in E_(p-1-k) (start end) is a row of order k of the
# finish end, so d'_k <= n - dim E_(p-1-k), and likewise d_k <= n - dim E'_(p-1-k).
import sys
import mpmath as mp
from mpmath import mpf


def load(fn):
    a, b, n = {}, {}, 0
    for line in open(fn):
        s = line.split()
        if not s or s[0].startswith('#'):
            continue
        if s[0] == 'a':
            a[(int(s[1]), int(s[2]))] = mpf(s[3]); n = max(n, int(s[1]))
        elif s[0] == 'b':
            b[int(s[1])] = mpf(s[2]); n = max(n, int(s[1]))
        else:
            raise ValueError('unexpected line: ' + line[:60])
    A = [[mpf(0)] * n for _ in range(n)]
    for (i, j), v in a.items():
        assert j < i, (i, j)
        A[i - 1][j - 1] = v
    bb = [b.get(i + 1, mpf(0)) for i in range(n)]
    c = [mp.fsum(A[i]) for i in range(n)]
    return A, bb, c


def matvec(M, v):
    return [mp.fdot(row, v) for row in M]


def norm(v):
    return mp.sqrt(mp.fdot(v, v))


def span_levels(L1, c, v0, kmax, tau, polyop1, track_poly, K):
    """L1: matrix for the integration letter; c: nodes (multiplication letter); v0: start column.
    polyop1(p) -> polynomial of the integration letter (coefficient lists of length K+1).
    Returns list of (dim, smallest kept, largest rejected, admissibility residual) for k = 0..kmax."""
    n = len(v0)
    nv = norm(v0)
    Q = [[x / nv for x in v0]]
    Pq = [[mpf(1) / nv] + [mpf(0)] * K]          # polynomial of each basis vector
    out = [(1, nv, mpf(0), mpf(0))]
    for k in range(1, kmax + 1):
        cols, pols = [], []
        for q, pq in zip(Q, Pq):
            for op in (0, 1):
                if op == 0:
                    x = matvec(L1, q); px = polyop1(pq) if track_poly else None
                else:
                    x = [ci * qi for ci, qi in zip(c, q)]
                    px = ([mpf(0)] + pq[:-1]) if track_poly else None
                s = norm(x)
                if s == 0:
                    continue
                x = [xi / s for xi in x]
                if track_poly:
                    px = [pi / s for pi in px]
                for _ in range(2):               # project twice
                    for qq, pqq in zip(Q, Pq):
                        h = mp.fdot(qq, x)
                        x = [xi - h * qi for xi, qi in zip(x, qq)]
                        if track_poly:
                            px = [pi - h * pj for pi, pj in zip(px, pqq)]
                cols.append(x); pols.append(px)
        m = len(cols)
        X = mp.matrix(n, m)
        for j, x in enumerate(cols):
            for i in range(n):
                X[i, j] = x[i]
        full = bool(track_poly and m > n)
        U, S, V = mp.svd_r(X, full_matrices=full, compute_uv=True)
        sv = [S[i] for i in range(len(S))]
        r = sum(1 for s in sv if s > tau)
        kept = min(sv[:r]) if r else mpf(0)
        rej = max(sv[r:]) if r < len(sv) else mpf(0)
        # right singular vectors: rows of V (V is the transposed matrix of right vectors)
        adm = mpf(0)
        newQ, newP = [], []
        if track_poly:
            Pn = max(mpf(1), max(norm(p) for p in pols))
        for i in range(len(sv)):
            w = [V[i, j] for j in range(m)]
            if track_poly:
                pw = [mp.fsum(w[j] * pols[j][d] for j in range(m)) for d in range(K + 1)]
            if i < r:
                newQ.append([U[l, i] for l in range(n)])
                if track_poly:
                    newP.append([x / sv[i] for x in pw])
            elif track_poly:
                adm = max(adm, norm(pw) / Pn)
        if full:   # right null space of X (m > n): its polynomial combinations must vanish too
            for i in range(len(sv), m):
                w = [V[i, j] for j in range(m)]
                pw = [mp.fsum(w[j] * pols[j][d] for j in range(m)) for d in range(K + 1)]
                adm = max(adm, norm(pw) / Pn)
        if not track_poly:
            newP = [None] * len(newQ)
        assert len(newP) == len(newQ)
        Q += newQ; Pq += newP
        assert len(Q) == len(Pq)
        out.append((len(Q), kept, rej, adm))
        if len(Q) == n and not track_poly:
            for kk in range(k + 1, kmax + 1):
                out.append((n, mpf(0), mpf(0), mpf(0)))
            break
    return out


def Jfwd(p):      # int_0^t
    return [mpf(0)] + [p[i] / (i + 1) for i in range(len(p) - 1)]


def Jstar(p):     # int_t^1 = (int_0^1) - int_0^t
    q = Jfwd(p)
    tot = mp.fsum(p[i] / (i + 1) for i in range(len(p)))
    q = [-x for x in q]
    q[0] += tot
    return q


def main():
    fn, p, dps, tau = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), mpf(sys.argv[4])
    mp.mp.dps = dps
    tau = mpf(sys.argv[4])
    A, b, c = load(fn)
    n = len(b)
    AT = [[A[j][i] for j in range(n)] for i in range(n)]
    e = [mpf(1)] * n
    kh = p // 2
    K = kh + 1
    print(f'# {fn}  p = {p}  n = {n}  dps = {dps}  tau = {mp.nstr(tau, 3)}')
    # D(1)-type check: b^T A = b^T (1 - C)
    d1 = max(abs(mp.fdot([A[i][j] for i in range(n)], b) - b[j] * (1 - c[j])) for j in range(n))
    print(f'# max |b^T A - b^T(1-C)| = {mp.nstr(d1, 3)}')
    res = {}
    for name, L, v0, pop in (('start', A, e, Jfwd), ('finish', AT, b, Jstar)):
        lv = span_levels(L, c, v0, kh, tau, pop, True, K)
        res[name] = lv
        print(f'== {name} end, k = 0..{kh}: dim, d_k = dim-(k+1), smallest kept sv, largest rejected sv, admissibility residual')
        for k, (d, kept, rej, adm) in enumerate(lv):
            print(f'  k={k:2d} dim={d:3d} d={d - k - 1:3d} kept>={mp.nstr(kept, 3):>10s} rej<={mp.nstr(rej, 3):>10s} adm={mp.nstr(adm, 3)}')
        print('  d-sequence (k=1..):', ' '.join(str(lv[k][0] - k - 1) for k in range(1, kh + 1)))
    # dual bound: long spans without polynomials
    for name, L, v0, other in (('start', A, e, 'finish'), ('finish', AT, b, 'start')):
        lv = span_levels(L, c, v0, p - 2, tau, None, False, K)
        print(f'== dual: dim of the {name} end at lengths p-1-k gives d_k <= n - dim for the {other} end')
        dl = []
        for k in range(1, kh + 1):
            Lk = p - 1 - k
            d, kept, rej, _ = lv[Lk]
            bound = n - d
            direct = res[other][k][0] - k - 1
            dl.append(bound)
            print(f'  k={k:2d} len={Lk:2d} dim={d:3d} kept>={mp.nstr(kept, 3):>10s} rej<={mp.nstr(rej, 3):>10s}  bound d_k<={bound:3d}  direct d_k={direct:3d}')
        print(f'  {other} bound sequence:', ' '.join(map(str, dl)))


if __name__ == '__main__':
    main()
