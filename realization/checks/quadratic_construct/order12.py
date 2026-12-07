"""The 22-stage example at order 12 (and one linear/nonlinear step), own code, 60 digits; input data have 35 digits.
Input: search/solutions/s17_p11_zhang_rkresearch.txt only."""
import os, sys, random, itertools
import mpmath as mp
mp.mp.dps = 60; TOL = mp.mpf(10) ** -18
HERE = os.path.dirname(os.path.abspath(__file__)); n = 17
A = [[mp.mpf(0)] * n for _ in range(n)]; b = [mp.mpf(0)] * n
for l in open(os.path.join(HERE, "..", "..", "..", "search", "solutions", "s17_p11_zhang_rkresearch.txt")):
    q = l.split()
    if q and q[0] == "a": A[int(q[1]) - 1][int(q[2]) - 1] = mp.mpf(q[3])
    elif q and q[0] == "b": b[int(q[1]) - 1] = mp.mpf(q[2])
dot = mp.fdot
def words(A, L, z=None):
    c = [mp.fsum(r) for r in A] if z is None else z[1]; v0 = [mp.mpf(1)] * len(A) if z is None else z[0]
    lev = [(v0, mp.mpf(1))]; out = [lev]
    for j in range(1, L + 1):
        lev = [t for v, q in lev for t in (([dot(r, v) for r in A], q / j), ([x * y for x, y in zip(c, v)], q))]; out.append(lev)
    return out
def resid(A, b, L): return [max(abs(dot(b, v) - q / (j + 1)) for v, q in lev) for j, lev in enumerate(words(A, L))]
print("17-stage method: residuals by |w| 0..11:", [mp.nstr(x, 2) for x in resid(A, b, 11)])
E = 5; X = [[v[i] for lev in words(A, E) for v, q in lev] for i in range(n)]
# earliest independent rows by orthogonalization
Qb = []; pv = []; acc = []; rej = []
for i in range(n):
    r = X[i][:]; s0 = mp.sqrt(dot(r, r))
    for _ in range(2):
        for u in Qb: f = dot(u, r); r = [x - f * y for x, y in zip(r, u)]
    s = mp.sqrt(dot(r, r)) / s0
    if s > TOL: Qb.append([x / (s * s0) for x in r]); pv.append(i); acc.append(s)
    else: rej.append(s)
m = len(pv); print(f"dim E_5 = {m}, rows {[i+1 for i in pv]}, smallest accepted {mp.nstr(min(acc),3)}, largest rejected {mp.nstr(max(rej),3)}")
G = mp.matrix(m, m)
for i in range(m):
    for j in range(m): G[i, j] = dot(X[pv[i]], Qb[j])                   # X[pv] = G Q
Gi = G ** -1; Lm = [[mp.fsum(dot(X[i], Qb[j]) * Gi[j, k] for j in range(m)) for k in range(m)] for i in range(n)]
B = [[mp.fsum(A[pv[i]][s] * Lm[s][k] for s in range(pv[i])) for k in range(m)] for i in range(m)]
print("compression: largest entry of B on or above the diagonal", mp.nstr(max(abs(B[i][k]) for i in range(m) for k in range(i, m)), 2))
for i in range(m):
    for k in range(i, m): B[i][k] = mp.mpf(0)
def coef(B, e):
    """rows giving the coefficients of t^0..t^e, least squares over all words of length <= e"""
    W = [(v, q, j) for j, lev in enumerate(words(B, e)) for v, q in lev]; m = len(B)
    M = mp.matrix(m, m); R = mp.matrix(m, e + 1)
    for v, q, j in W:
        for i in range(m):
            R[i, j] += v[i] * q
            for k in range(m): M[i, k] += v[i] * v[k]
    S = mp.lu_solve(M, R[:, 0]); cols = [mp.lu_solve(M, R[:, d]) for d in range(e + 1)]
    res = max(abs(dot([cols[d][i] for i in range(m)], v) - (q if d == j else 0)) for v, q, j in W for d in range(e + 1))
    return [[cols[d][i] for i in range(m)] for d in range(e + 1)], res
ct = [mp.fsum(r) for r in B]; Bd, res = coef(B, E); print("admissible at 5, residual", mp.nstr(res, 3))
Z = [s for s in range(m) if max(abs(Bd[d][s]) for d in range(E + 1)) < TOL]
print("nodes", [mp.nstr(x, 6) for x in ct], "\nstages with unit column in F_5:", [s + 1 for s in Z])
same = lambda x, y: abs(x - y) < mp.mpf(10) ** -20
need = [];
for s in reversed(Z):
    if not any(same(ct[q], ct[s]) for q in range(s + 1, m)) and not any(same(ct[s], x) for x in need): need.append(ct[s])
print("nodes that need a coincidence:", [mp.nstr(x, 6) for x in need]); assert len(need) == 2
def joined(v1, v2):
    D = v1 * need[1] - v2 * need[0]; h1, h2 = (need[1] - need[0]) / D, (v1 - v2) / D
    A1 = [[h1 * x for x in r] for r in B]; At = [[h2 * x for x in r] for r in B]; c1 = [h1 * x for x in ct]
    Phi = [[x / h1 ** d for x in Bd[d]] for d in range(E + 1)] + [[mp.mpf(0)] * m]; Bt = [[x / h2 ** d for x in Bd[d]] for d in range(E + 1)]
    S2 = [[At[m - 1 - j][m - 1 - i] for j in range(m)] for i in range(m)]; c2 = [1 - h2 * ct[m - 1 - i] for i in range(m)]
    Y = [[mp.fsum(mp.beta(d + 1, q + 1) * Bt[d][m - 1 - s] for d in range(E + 1)) for s in range(m)] for q in range(E + 2)]
    tp = [[(Phi[d - 1][v] if d else 0) - c1[v] * Phi[d][v] for v in range(m)] for d in range(E + 2)]
    PA = [[mp.fsum(Phi[d][u] * A1[u][v] for u in range(m)) for v in range(m)] for d in range(E + 2)]
    jp = [[(Phi[d - 1][v] / d if d else 0) - PA[d][v] for v in range(m)] for d in range(E + 2)]
    W = [[mp.mpf(0)] * m for _ in range(m)]; gap = mp.inf
    for s in range(m):
        for v in range(m):
            R = mp.fsum(Y[d][s] * tp[d][v] for d in range(E + 2)); dc = c2[s] - c1[v]
            if abs(dc) < mp.mpf(10) ** -20:
                if not (m - 1 - s) in Z: return None
                W[s][v] = mp.mpf(1)
            else: W[s][v] = R / dc; gap = min(gap, abs(dc))
    N = 2 * m; T = [[mp.mpf(0)] * N for _ in range(N)]
    for i in range(m):
        for j in range(m):
            T[i][j] = A1[i][j]; T[m + i][m + j] = S2[i][j]
            T[m + i][j] = mp.fsum(Y[d][i] * jp[d][j] for d in range(E + 2)) + mp.fsum(W[i][u] * A1[u][j] for u in range(m)) - mp.fsum(S2[i][u] * W[u][j] for u in range(m))
    z = [mp.mpf(1)] * m + [mp.fsum(r) for r in W]; c = c1 + c2
    bb = [mp.fsum(Phi[d][v] / (d + 1) for d in range(E + 1)) - mp.fsum(W[s][v] for s in range(m)) for v in range(m)] + [mp.mpf(1)] * m
    for s in range(m, N):
        if abs(z[s]) < mp.mpf(10) ** -15:
            q = next((q for q in range(m, s) if same(c[q], c[s]) and abs(z[q]) > mp.mpf(10) ** -15), None)
            if q is None: return None
            T[s] = [x + y for x, y in zip(T[s], T[q])]
            for i in range(N): T[i][q] -= T[i][s]
            bb[q] -= bb[s]; z[s] += z[q]
    T = [[T[i][j] * z[j] / z[i] if j < i else mp.mpf(0) for j in range(N)] for i in range(N)]; bb = [x * y for x, y in zip(bb, z)]
    return T, bb, c, h1, h2, gap
dist = []
for x in ct:
    if x > TOL and not any(same(x, y) for y in dist): dist.append(x)
best = None
for v1, v2 in itertools.permutations(dist, 2):
    if same(v1 * need[1], v2 * need[0]): continue
    J = joined(v1, v2)
    if J is None: continue
    a = max(abs(x) for r in J[0] for x in r); bm = max(map(abs, J[1]))
    if best is None or max(a, bm) < best[0]: best = (max(a, bm), a, bm, J)
_, a, bm, (T, bb, c, h1, h2, gap) = best; N = len(T)
print(f"{N} stages, h1={mp.nstr(h1,8)}, h2={mp.nstr(h2,8)}; max|a|={mp.nstr(a,4)}, max|b|={mp.nstr(bm,4)}, nodes in [{mp.nstr(min(c),4)},{mp.nstr(max(c),4)}]")
print("c = A1 residual", mp.nstr(max(abs(mp.fsum(r) - x) for r, x in zip(T, c)), 2))
print("largest residual of the conditions with |w| = 0..12:", [mp.nstr(x, 2) for x in resid(T, bb, 12)])
Ac = [dot(r, c) for r in T]; Ac2 = [dot(r, [x * x for x in c]) for r in T]
print("b.(Ac)^2 - 1/20 =", mp.nstr(dot(bb, [x * x for x in Ac]) - mp.mpf(1) / 20, 3))
# ---- one step, as in ../quadratic/numeric.py
Ms = [mp.matrix([[0, 1, 2], [-1, 1, 0], [1, 0, -1]]), mp.matrix([[1, 0, -1], [2, 0, 1], [0, 1, 1]]), mp.matrix([[0, -1, 1], [1, 1, 0], [-2, 0, 1]])]
t0 = mp.mpf(3) / 10; TT = [Ms[0] + t0 * Ms[1] + t0 ** 2 * Ms[2], Ms[1] + 2 * t0 * Ms[2], Ms[2]]
def ex(y0, h):
    Y = [y0]
    for k in range(80):
        v = mp.zeros(3, 1)
        for u in range(3):
            if k >= u: v += TT[u] * Y[k - u]
        Y.append(v / (k + 1))
    r = mp.zeros(3, 1)
    for k in range(80, -1, -1): r = r * h + Y[k]
    return r
y0 = mp.matrix([1, mp.mpf(1) / 2, -mp.mpf(1) / 3]); pe = None
for k in range(1, 8):
    h = mp.mpf(2) ** -k; K = []
    for i in range(N):
        Yi = y0.copy()
        for j in range(i): Yi += h * T[i][j] * K[j]
        t = c[i] * h; K.append((TT[0] + t * TT[1] + t * t * TT[2]) * Yi)
    r = y0.copy()
    for i in range(N): r += h * bb[i] * K[i]
    e = mp.norm(r - ex(y0, h)); print(f"  h=2^-{k}: error {mp.nstr(e,4)} exponent {'' if pe is None else mp.nstr(mp.log(pe/e,2),5)}"); pe = e
from trees import test_mp
print("classical conditions, largest residual (caterpillar, other) for orders 1..10:", [(mp.nstr(x, 2), mp.nstr(y, 2)) for x, y in test_mp(T, bb, 10)])
# rank of the rows b w, |w| <= 5, of the 17-stage method: 12 or more would prove dim E_5 <= 17-6 = 11 exactly; it is 11, so this argument gives only <= 12
c17 = [mp.fsum(r) for r in A]; lev = [b]; R = [b]
for j in range(5):
    lev = [x for v in lev for x in ([mp.fsum(v[i] * A[i][k] for i in range(k + 1, n)) for k in range(n)], [x * y for x, y in zip(v, c17)])]; R += lev
Qr = []; sz = []
R = [[x / mp.sqrt(dot(r, r)) for x in r] for r in R]
while True:
    R = [(dot(r, r), r) for r in R]; R.sort(key=lambda t: -t[0]); s, r = R[0]
    if s < mp.mpf(10) ** -40: break
    sz.append(mp.sqrt(s)); u = [x / mp.sqrt(s) for x in r]; R = [[x - dot(u, q) * y for x, y in zip(q, u)] for _, q in R]
    if len(sz) == n: break
print("dim Eh_5 (numerical) =", len(sz), "pivots", [mp.nstr(x, 2) for x in sz])
