"""Float64 check of all rooted trees through order P (and order P+1) for an ERK tableau file.
Trees as t = s + child u (u >= last child of s). Usage: python3 treecheck_np.py FILE S P"""
import sys, numpy as np
f, S, P = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
A = np.zeros((S, S)); b = np.zeros(S)
for l in open(f):
    w = l.split()
    if not w or w[0].startswith('#'): continue
    if w[0] == 'a': A[int(w[1])-1, int(w[2])-1] = float(w[3])
    elif w[0] == 'b': b[int(w[1])-1] = float(w[2])
start = {1: 0}; cnt = {1: 1}
phi = [np.ones((1, S))]; aphi = [phi[0] @ A.T]; gam = [np.array([1.0])]; last = [np.array([-1])]
ids_lo = {1: 0}
def block(n):
    return phi[n-1], aphi[n-1], gam[n-1], last[n-1]
total = 1
for n in range(2, P+2):
    Ph, AP, G, L = [], [], [], []
    for m in range(1, n):
        ps, _, gs, ls = block(m); _, au, gu, _ = block(n-m)
        uid = start[n-m] + np.arange(cnt[n-m])
        for i in range(cnt[m]):
            mask = uid >= ls[i]
            if not mask.any(): continue
            sel = np.nonzero(mask)[0]
            Ph.append(ps[i][None, :] * au[sel]); G.append(n * gs[i] / m * gu[sel]); L.append(uid[sel])
    Ph = np.vstack(Ph); G = np.concatenate(G); L = np.concatenate(L)
    start[n] = total; cnt[n] = len(G); total += len(G)
    res = (Ph @ b) - 1.0/G
    print(f'order {n}: {len(G)} trees, max |b.Phi - 1/gamma| = {np.abs(res).max():.2e}, max relative (times gamma) = {np.abs(res*G).max():.2e}', flush=True)
    if n <= P:
        phi.append(Ph); aphi.append(Ph @ A.T); gam.append(G); last.append(L)
print('trees through order P:', sum(cnt[k] for k in range(1, P+1)))
