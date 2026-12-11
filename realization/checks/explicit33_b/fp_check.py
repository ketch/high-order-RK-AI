"""First-part check (checker B, realization/explicit33): stage orders, marks and dense output of the leading block of a tableau.
Usage: python3 fp_check.py FILE STAGES N1 K SEED DPS [NTREES]
FILE: the full tableau (lines "a i j value", "b i value"); only rows/columns 1..N1 are used (the first part, as embedded in
the final method, i.e. scaled by the factor of the join; all tests below are invariant under this scaling).
Claims tested (NOTES of explicit33, Sec. 1 and 5): the first part has dense order K+1, i.e. there are rows B_0..B_K over its
N1 stages with  B_d . X(tau) = (|tau|/gamma(tau)) [d = |tau|-1]  for all rooted trees tau with |tau| <= K+1, where X(tau) is the
product of the stage vectors of the subtrees of the root; and its marks (stages of order K+1) satisfy
Phi_s(tau) = c_s^|tau| / gamma(tau) for |tau| <= K+1.
Method (own code, not the author's fbuild.py/parts.py):
 1. Generic elements of the forest spans F_k (k = 0..K+1 vertices) restricted to the first N1 stages, built as random
    combinations (as in forest_random.py, but written anew): pairs (v, kappa), v = product of stage vectors of the trees,
    kappa = product of 1/gamma. M = N1+10 generic elements per k.
 2. Stage order of every stage s: the first tree order k+1 at which |(A v)_s - c_s^(k+1) kappa/(k+1)| (relative) exceeds TOLS.
 3. Dense output: unknown rows B_d, d = 0..K, from all generic elements with k <= K vertices by least squares (own Householder
    QR); largest relative residual by order. Negative control: the same with k <= K+1 and one more row B_(K+1).
 4. A sample of explicit random trees (NTREES per order, orders 1..K+2): elementary weights computed tree by tree; the marks
    and the rows B_d of step 3 tested on them.
Numerical evidence [N], not a proof."""
import sys, random
from mpmath import mp, mpf, fdot, nstr
f, n, N1, K, seed, dps = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
NTREES = int(sys.argv[7]) if len(sys.argv) > 7 else 20
mp.dps = dps; random.seed(seed); TOLS = mpf(10)**-50
rows = [dict() for _ in range(N1)]
for l in open(f):
    w = l.split()
    if not w or w[0][0] == '#' or w[0] != 'a': continue
    i, j = int(w[1]) - 1, int(w[2]) - 1; assert 0 <= j < i < n
    if i < N1: rows[i][j] = mpf(w[3])
A = [(list(r.keys()), list(r.values())) for r in rows]; c = [mp.fsum(v) for _, v in A]
Av = lambda v: [fdot(a, [v[j] for j in J]) if J else mpf(0) for J, a in A]
R = lambda: mpf(random.randrange(-10**9, 10**9))/10**9
def comb(S):
    L = random.sample(S, min(3, len(S))); cs = [R() for _ in L]
    return [fdot(cs, x) for x in zip(*L)]
M = N1 + 10; F = [[[mpf(1)]*(N1 + 1)]]; T = [None]; vo = [None]*N1; stage_def = []; stage_abs = []
for k in range(K + 2):                       # forests with k vertices -> trees with k+1 vertices
    worst = [mpf(0)]*N1; absw = [mpf(0)]*N1
    T.append([])
    for v in F[k]:
        u = Av(v[:N1]); kap = v[N1]/(k + 1); T[k + 1].append(u + [kap])
        for s in range(N1):
            ex = c[s]**(k + 1)*kap; sz = max(fdot([abs(x) for x in A[s][1]], [abs(v[j]) for j in A[s][0]]) if A[s][0] else mpf(0), abs(ex), mpf(10)**-300)
            worst[s] = max(worst[s], abs(u[s] - ex)/sz); absw[s] = max(absw[s], abs(u[s] - ex))
    for s in range(N1):
        if vo[s] is None and worst[s] > TOLS: vo[s] = k + 1
    stage_def.append(worst); stage_abs.append(absw)
    if k == K + 1: break
    G = []
    for _ in range(M):
        g = [mpf(0)]*(N1 + 1)
        for i in range(1, k + 2):
            t, u, cc = comb(T[i]), comb(F[k + 1 - i]), R()
            g = [x + cc*y*z for x, y, z in zip(g, t, u)]
        m = max(abs(x) for x in g); G.append([x/m for x in g])
    F.append(G)
print('file', f.split('/')[-1], 'first', N1, 'stages, K =', K, 'seed', seed, 'dps', dps)
print('stage order of each stage (first tree order whose condition fails, relative tolerance 1e-50; None: holds through order %d):' % (K + 2))
print('  ', ' '.join('%d:%s' % (s + 1, vo[s]) for s in range(N1)))
print('stages after the seed (41..%d): stage order, node, absolute stage error |(A v)_s - c_s^(k+1) kappa/(k+1)| (generic v with max entry 1)' % N1)
print('   at the first failing tree order, and the largest over tree orders 1..%d:' % (K + 2))
for s_ in range(40, N1):
    fo = vo[s_]
    print('   stage %d: stage order %s, node %s, error at order %s: %s, largest through order %d: %s' % (s_ + 1, (fo - 1) if fo else '>= %d' % (K + 2),
          nstr(c[s_], 6), fo, nstr(stage_abs[fo - 1][s_], 3) if fo else '-', K + 2, nstr(max(stage_abs[k][s_] for k in range(K + 2)), 3)))
hi = [s for s in range(N1) if vo[s] is None or vo[s] > K + 1]
print('stages with stage order >= K+1 = %d (conditions hold through trees of order %d):' % (K + 1, K + 1), [s + 1 for s in hi])
print('   their nodes:', [nstr(c[s], 12) for s in hi])
print('   largest relative defect of these stages through order %d: %s; at order %d (beyond the claim): %s' % (K + 1,
      nstr(max(stage_def[k][s] for k in range(K + 1) for s in hi), 3), K + 2, ' '.join('%d:%s' % (s + 1, nstr(stage_def[K + 1][s], 2)) for s in hi)))

def householder_ls(rowsM, rhs, rtol=mpf(10)**-40):
    """least squares with column pivoting for several right-hand sides; columns whose remaining norm falls below rtol times the
    first pivot are dropped (their unknowns set to 0: a basic solution, since the forest spans may have dimension < N1).
    Returns the solutions (one per rhs), the pivot sizes and the numerical rank."""
    m, nn = len(rowsM), len(rowsM[0]); Q = [list(r) for r in rowsM]; B = [list(r) for r in rhs]; q = len(B[0])
    perm = list(range(nn)); piv = []; r = 0
    for j in range(nn):
        norms = [mp.sqrt(mp.fsum(Q[i][jj]**2 for i in range(j, m))) for jj in range(j, nn)]
        p = max(range(len(norms)), key=lambda x: norms[x]) + j
        if piv and norms[p - j] < rtol*piv[0]: break
        for row in Q: row[j], row[p] = row[p], row[j]
        perm[j], perm[p] = perm[p], perm[j]
        col = [Q[i][j] for i in range(j, m)]; al = mp.sqrt(mp.fsum(x*x for x in col))
        if col[0] > 0: al = -al
        vv = col[:]; vv[0] -= al; vn = mp.fsum(x*x for x in vv)
        for jj in range(j, nn):
            sc = 2*fdot(vv, [Q[i][jj] for i in range(j, m)])/vn
            for i in range(j, m): Q[i][jj] -= sc*vv[i - j]
        for jj in range(q):
            sc = 2*fdot(vv, [B[i][jj] for i in range(j, m)])/vn
            for i in range(j, m): B[i][jj] -= sc*vv[i - j]
        piv.append(abs(Q[j][j])); r = j + 1
    X = [[mpf(0)]*q for _ in range(nn)]
    for jj in range(q):
        for j in range(r - 1, -1, -1):
            X[j][jj] = (B[j][jj] - fdot([Q[j][l] for l in range(j + 1, r)], [X[l][jj] for l in range(j + 1, r)]))/Q[j][j]
    sol = [[mpf(0)]*nn for _ in range(q)]
    for j in range(nn):
        for jj in range(q): sol[jj][perm[j]] = X[j][jj]
    return sol, piv, r

def dense(kmax):
    """rows B_0..B_kmax from the generic forests with k <= kmax vertices; returns B and the largest relative residual by k"""
    rws, rhs, kk = [], [], []
    for k in range(kmax + 1):
        for v in F[k]:
            rws.append(v[:N1]); rhs.append([v[N1] if d == k else mpf(0) for d in range(kmax + 1)]); kk.append(k)
    Bs, diag, rk = householder_ls(rws, rhs)
    res = [mpf(0)]*(kmax + 1)
    for r, t, k in zip(rws, rhs, kk):
        for d in range(kmax + 1):
            val = fdot(Bs[d], r); sz = max(fdot([abs(x) for x in Bs[d]], [abs(x) for x in r]), abs(t[d]), mpf(10)**-300)
            res[k] = max(res[k], abs(val - t[d])/sz)
    return Bs, res, diag, rk
Bs, res, diag, rk = dense(K)
print('dense output, B_0..B_%d by least squares from %d generic forests with <= %d vertices (%d unknowns per row):' % (K, sum(len(F[k]) for k in range(K + 1)), K, N1))
print('   numerical rank %d of %d (pivoted QR, cut at 1e-40 relative); pivots %s .. %s' % (rk, N1, nstr(max(diag), 3), nstr(min(diag), 3)))
print('   largest relative residual for trees of order 1..%d:' % (K + 1), ' '.join(nstr(x, 2) for x in res))
_, res2, _, rk2 = dense(K + 1)
print('negative control, dense order K+2 = %d (rows B_0..B_%d, forests with <= %d vertices): residuals by order 1..%d:' % (K + 2, K + 1, K + 1, K + 2), ' '.join(nstr(x, 2) for x in res2))

# explicit random trees: a tree is a sorted tuple of its subtrees; () is the single vertex
def rand_tree(k):
    if k == 1: return ()
    parts = []; r = k - 1
    while r > 0:
        p = random.randint(1, r); parts.append(rand_tree(p)); r -= p
    return tuple(sorted(parts))
order = lambda t: 1 + sum(order(s) for s in t)
memo = {}
def phi(t):
    """stage vector of tree t and gamma(t)"""
    if t in memo: return memo[t]
    X = [mpf(1)]*N1; g = mpf(order(t))
    for s in t:
        u, gs, _ = phi(s); X = [x*y for x, y in zip(X, u)]; g *= gs
    memo[t] = (Av(X), g, X); return memo[t]
print('sample of %d random trees per order (explicit elementary weights): largest relative defect' % NTREES)
print('   order  marks(stage order K+1)  dense output (B_d of step 3)')
for k in range(1, K + 3):
    wm = wd = mpf(0)
    for _ in range(NTREES):
        t = rand_tree(k); u, g, X = phi(t)
        for s in hi:
            ex = c[s]**k/g; sz = max(fdot([abs(x) for x in A[s][1]], [abs(X[j]) for j in A[s][0]]) if A[s][0] else mpf(0), abs(ex), mpf(10)**-300); wm = max(wm, abs(u[s] - ex)/sz)
        for d in range(K + 1):
            tg = k/g if d == k - 1 else mpf(0); val = fdot(Bs[d], X); sz = max(fdot([abs(x) for x in Bs[d]], [abs(x) for x in X]), abs(tg), mpf(10)**-300)
            wd = max(wd, abs(val - tg)/sz)
    print('   %3d    %s    %s' % (k, nstr(wm, 3), nstr(wd, 3) if k <= K + 1 else '-  (marks: beyond the claimed order; dense: no row B_%d)' % (K + 1)))
