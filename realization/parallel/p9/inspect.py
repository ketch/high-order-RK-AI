# Inspect stored depth-p tableaux: levels, nodes, D(1) row residual, stage orders (float64, quick look).
import sys, numpy as np
def load(fn):
    A = {}; b = {}; s = 0
    for ln in open(fn):
        if ln.startswith('#') or not ln.strip(): continue
        t = ln.split()
        if t[0] == 'a': i, j = int(t[1]), int(t[2]); A[(i, j)] = float(t[3]); s = max(s, i)
        elif t[0] == 'b': i = int(t[1]); b[i] = float(t[2]); s = max(s, i)
    M = np.zeros((s, s)); bb = np.zeros(s)
    for (i, j), v in A.items(): M[i-1, j-1] = v
    for i, v in b.items(): bb[i-1] = v
    return M, bb
for fn in sys.argv[1:]:
    A, b = load(fn); s = len(b); c = A.sum(1)
    lev = [0]*s
    for i in range(s):
        for j in range(i):
            if abs(A[i, j]) > 1e-30: lev[i] = max(lev[i], lev[j]+1)
    rho = b*(1-c) - b@A
    so = []
    for i in range(s):
        k = 0
        while k < 12 and abs((A@c**k)[i] - c[i]**(k+1)/(k+1)) < 1e-12: k += 1
        so.append(k)
    print(fn); print(' lev ', lev); print(' c   ', np.round(c, 4)); print(' b   ', np.round(b, 4))
    print(' rho ', np.round(rho, 6)); print(' stage order', so)
