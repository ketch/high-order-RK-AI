"""Rank of the Jacobian of the 53272 order conditions with respect to the 325 coefficients (CHECK.md, Section 7).
Double precision chooses 322 trees [N]; ball arithmetic proves that their gradients are independent [I].   python3 tangent.py FILE   (FILE: output of certify.py with 240 digits)"""
import sys, time
import numpy as np, scipy.linalg as sl
import ball
BITS = 900; ball.P = BITS; ball.ONE = 1 << BITS
from ball import B, Q, lg
T0 = time.time(); n = 25; As = [['0']*n for _ in range(n)]; bs = ['0']*n; RANK = int(sys.argv[2]) if len(sys.argv) > 2 else 322
assert 'within 1e-239 ' in open(sys.argv[1]).readline()
for l in open(sys.argv[1]):
    w = l.split()
    if w[0] == 'a': As[int(w[1])-1][int(w[2])-1] = w[3]
    if w[0] == 'b': bs[int(w[1])-1] = w[2]
A = np.array([[float(x) for x in r] for r in As]); b = np.array([float(x) for x in bs]); idx = [(i, j) for i in range(n) for j in range(i)]; m = len(idx); I, Jx = np.array(idx).T
kids = []; order = []; F = []; V = []                                        # tree i: children, order, forest vector, A*(forest vector)
def forests(k, top):
    if k == 0: yield np.ones(n), (); return
    for i in range(top, -1, -1):
        if order[i] <= k:
            for u, f in forests(k-order[i], i): yield u*V[i], f+(i,)
for o in range(1, 15):
    new = [(o, f, u, A@u) for u, f in forests(o-1, len(kids)-1)]
    for o_, f, u, v in new: order.append(o_); kids.append(f); F.append(u); V.append(v)
def grad(f, u):                                                             # reverse mode, double precision
    G = np.zeros((n, n))
    def down(adj, f):
        for t, k in enumerate(f):
            ad = adj.copy()
            for s, q in enumerate(f):
                if s != t: ad = ad*V[q]
            G[:] += np.outer(ad, F[k])
            if kids[k]: down(ad@A, kids[k])
    down(b, f); return np.concatenate([G[I, Jx], u])
M = np.empty((len(kids), m+n))
for i in range(len(kids)): r = grad(kids[i], F[i]); M[i] = r/np.linalg.norm(r)
cs = np.linalg.norm(M, axis=0); M /= cs; M /= np.linalg.norm(M, axis=1)[:, None]; print('matrix', M.shape, 'time %.0f s' % (time.time()-T0), flush=True)
R = np.linalg.qr(M, mode='r'); s = np.linalg.svd(R, compute_uv=False); print('[N] singular values 316..325 of the scaled Jacobian:', ' '.join('%.1e' % x for x in s[315:]))
piv = sl.qr(M.T, mode='r', pivoting=True, overwrite_a=True, check_finite=False)[1][:600]; del M; print('candidates', len(piv), 'time %.0f s' % (time.time()-T0), flush=True)
# ---------- ball arithmetic: entries of the certified tableau with radius 1e-239 ----------
rad = ball.ONE//10**239+1; z = Q(0)
Ab = [[B(Q(As[i][j]).m, rad+1) if j < i else z for j in range(n)] for i in range(n)]; bb = [B(Q(x).m, rad+1) for x in bs]
def prod(vs):
    r = [Q(1)]*n
    for v in vs: r = [x*y for x, y in zip(r, v)]
    return r
memo = {}
def vec(i):                                                                 # A * (forest vector of tree i)
    if i not in memo: f = prod([vec(k) for k in kids[i]]); memo[i] = (f, [sum((Ab[p][q]*f[q] for q in range(p)), z) for p in range(n)])
    return memo[i][1]
def gradient(f):
    g = [z]*m; gb = prod([vec(k) for k in f])
    def down(adj, f):                                                       # adj: derivative with respect to the forest vector
        vs = [vec(k) for k in f]
        for t, k in enumerate(f):
            ad = [x*y for x, y in zip(adj, prod(vs[:t]+vs[t+1:]))]; fk = memo[k][0]   # derivative with respect to A*(vector of child k)
            for e, (i, j) in enumerate(idx): g[e] = g[e]+ad[i]*fk[j]
            if kids[k]: down([sum((ad[p]*Ab[p][q] for p in range(q+1, n)), z) for q in range(n)], kids[k])
    down(bb, f); return g+gb
err = 0; done = []; small = None; skipped = 0                                # done: (pivot column, reduced row)
for p in piv:                                                               # reduce the gradient by the rows found so far; keep it if its largest entry is certified nonzero
    r = gradient(kids[p]); u = np.array([float(x.m/ball.ONE) for x in r]); v = grad(kids[p], F[p]); nv = np.linalg.norm(v); err = max(err, abs(u-v).max()/nv); top = max(abs(x.m) for x in r)
    for j, pk, cols in done:
        if r[j].m == 0 == r[j].r: continue
        q = r[j]
        for c in cols: r[c] = r[c]-q*pk[c]
        r[j] = z                                                            # exact zero after the elimination step
    j = max(range(m+n), key=lambda j: abs(r[j].m)); e = r[j]
    if abs(e.m) <= 10**6*e.r or abs(e.m)*10**45 < top: skipped += 1; continue     # dependent as far as these balls show: not used
    if small is None or abs(e.m)-e.r < small[0]: small = (abs(e.m)-e.r, e.r)
    r = [x if x.m == 0 == x.r else x/e for x in r]; used = {d[0] for d in done} | {j}; done.append((j, r, [c for c in range(m+n) if c not in used]))
    if len(done) >= 310: print('  rank >= %d after %d candidates, pivot %s +/- %s' % (len(done), len(done)+skipped, lg(e.m), lg(e.r)), flush=True)
    if len(done) == RANK: break
print('gradients in ball arithmetic agree with double precision: %.1e' % err)
print('[I] %d independent gradients: rank >= %d of %d; smallest pivot %s, radius %s; %d candidates skipped; time %.0f s' % (len(done), len(done), m+n, lg(small[0]), lg(small[1]), skipped, time.time()-T0))
