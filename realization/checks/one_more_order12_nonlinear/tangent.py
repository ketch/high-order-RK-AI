"""[N] double precision: rank of the Jacobian of all 7813 conditions with respect to the 190 coefficients."""
import sys, numpy as np
A = np.zeros((19, 19)); b = np.zeros(19)
for l in open(sys.argv[1]):
    w = l.split()
    if w[0] == 'a': A[int(w[1])-1, int(w[2])-1] = float(w[3])
    if w[0] == 'b': b[int(w[1])-1] = float(w[2])
idx = [(i, j) for i in range(19) for j in range(i)]; n = 171; I = np.array([i for i, j in idx]); Jx = np.array([j for i, j in idx])
T = []; rows = []
def forests(m, top):
    if m == 0: yield np.ones(19), np.zeros((19, n)), 1; return
    for i in range(top, -1, -1):
        o, v, dv, g = T[i]
        if o <= m:
            for u, du, gg in forests(m-o, i): yield u*v, du*v[:, None]+u[:, None]*dv, g*gg
for o in range(1, 13):
    new = []
    for u, du, g in forests(o-1, len(T)-1):
        g *= o; r = np.concatenate([b@du, u])*g; rows.append(r/np.linalg.norm(r))
        if o < 12: dv = A@du; dv[I, np.arange(n)] += u[Jx]; new.append((o, A@u, dv, g))
    T += new
M = np.array(rows); s = np.linalg.svd(M/1.0, compute_uv=False); print(M.shape); print('singular values 170..190:', ' '.join('%.1e' % x for x in s[169:]))
cs = np.linalg.norm(M, axis=0); s = np.linalg.svd(M/cs, compute_uv=False); print('columns scaled:          ', ' '.join('%.1e' % x for x in s[169:]))
