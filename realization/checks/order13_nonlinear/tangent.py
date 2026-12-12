"""Rank of the Jacobian of the 20299 order conditions with respect to the 253 coefficients (CHECK.md, Section 7).
Double precision chooses 251 trees [N]; ball arithmetic proves that their gradients are independent [I].   python3 tangent.py ../../../search/solutions/s22_p13_realization_first.txt"""
import sys, time
import numpy as np, scipy.linalg as sl
import ball
ball.P = 1000; ball.ONE = 1 << 1000
from ball import B, Q, lg
T0 = time.time(); n = 22; As = [['0']*n for _ in range(n)]; bs = ['0']*n
for l in open(sys.argv[1]):
    w = l.split()
    if w[0] == 'a': As[int(w[1])-1][int(w[2])-1] = w[3]
    if w[0] == 'b': bs[int(w[1])-1] = w[2]
A = np.array([[float(x) for x in r] for r in As]); b = np.array([float(x) for x in bs]); idx = [(i, j) for i in range(n) for j in range(i)]; m = len(idx)
I, Jx = np.array(idx).T; ar = np.arange(m); T = []; rows = []; names = []
def forests(k, top):
    if k == 0: yield np.ones(n), np.zeros((n, m)), (); return
    for i in range(top, -1, -1):
        o, v, dv = T[i]
        if o <= k:
            for u, du, f in forests(k-o, i): yield u*v, du*v[:, None]+u[:, None]*dv, f+(i,)
kids = []                                                                   # kids[i]: children of tree i
for o in range(1, 14):
    new = []
    for u, du, f in forests(o-1, len(T)-1):
        r = np.concatenate([b@du, u]); rows.append(r/np.linalg.norm(r)); names.append(f)
        if o < 13: dv = A@du; dv[I, ar] += u[Jx]; new.append((o, A@u, dv)); kids.append(f)
    T += new
del T; M = np.array(rows); M = M/np.linalg.norm(M, axis=0); M = M/np.linalg.norm(M, axis=1)[:, None]; print('matrix', M.shape, 'time %.0f s' % (time.time()-T0), flush=True)
R = np.linalg.qr(M, mode='r'); s = np.linalg.svd(R, compute_uv=False); print('[N] singular values 245..253 of the scaled Jacobian:', ' '.join('%.1e' % x for x in s[244:]))
piv = sl.qr(M.T, mode='r', pivoting=True)[1][:251]; print('trees chosen', len(piv), 'time %.0f s' % (time.time()-T0), flush=True)
# ---------- ball arithmetic: entries of the certified tableau with radius 1e-109 ----------
rad = ball.ONE//10**109+1; z = Q(0)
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
    g = {}; vs = [vec(k) for k in f]; gb = prod(vs)
    def down(adj, f):                                                       # adj: derivative with respect to the forest vector
        vs = [vec(k) for k in f]
        for t, k in enumerate(f):
            ad = [x*y for x, y in zip(adj, prod(vs[:t]+vs[t+1:]))]; fk = memo[k][0]   # derivative with respect to A*(vector of child k)
            for e, (i, j) in enumerate(idx): g[e] = g.get(e, z)+ad[i]*fk[j]
            down([sum((ad[p]*Ab[p][q] for p in range(q+1, n)), z) for q in range(n)], kids[k])
    down(bb, f); return [g.get(e, z) for e in range(m)]+gb
G = [gradient(names[p]) for p in piv]
err = max(abs(np.array([float(x.m/ball.ONE) for x in g])/np.linalg.norm([float(x.m/ball.ONE) for x in g])-rows[p]).max() for g, p in zip(G, piv)); print('gradients in ball arithmetic agree with double precision: %.1e; time %.0f s' % (err, time.time()-T0), flush=True)
free = set(range(m+n)); small = None
for k in range(len(G)):
    j = max(free, key=lambda j: abs(G[k][j].m)); p = G[k][j]
    assert not p.has0(), 'pivot %d contains 0' % k
    small = min(small or p, p, key=lambda x: abs(x.m)-x.r); free.discard(j); cols = list(free)
    for i in range(k+1, len(G)):
        if G[i][j].m == 0 == G[i][j].r: continue
        q = G[i][j]/p; r = G[i]; pk = G[k]
        for c in cols: r[c] = r[c]-q*pk[c]
print('[I] %d independent gradients: rank >= %d of %d; smallest pivot %s +/- %s; time %.0f s' % (len(G), len(G), m+n, lg(small.m), lg(small.r), time.time()-T0))
