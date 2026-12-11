"""Check of the Newton chart of nvp.jl: for random (c, Ahat, bhat) with distinct nodes, the elementary weights
computed in the Newton basis equal those of the method A = G Ahat G^-1, b' = bhat' G^-1, G_ik = N_k(c_i), and A is
strictly lower triangular with A 1 = c. Python re-implementation of newton_mul / alpha_of (independent code)."""
import sys, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..'))
from trees import all_trees
rng = np.random.default_rng(3)
s, p = 7, 7
c = np.r_[0.0, rng.normal(size=s - 1)]
Ah = np.zeros((s, s)); Ah[1, 0] = 1.0
for i in range(2, s):
    for j in range(1, i):
        Ah[i, j] = rng.normal()
bh = np.r_[1.0, rng.normal(size=s - 1)]
T = np.diag(c) + np.diag(np.ones(s - 1), -1)          # multiplication by t in the Newton basis
def Nk(k, x):
    return np.prod([x - c[l] for l in range(k)]) if k else 1.0
def mul(u, w):
    acc = np.zeros(s); v = w.copy()
    for k in range(s):
        acc += u[k] * v
        v = (T - c[k] * np.eye(s)) @ v
    return acc
G = np.array([[Nk(k, c[i]) for k in range(s)] for i in range(s)])
A = G @ Ah @ np.linalg.inv(G); b = bh @ np.linalg.inv(G)
print("max |upper part of A incl. diagonal|:", np.max(np.abs(np.triu(A))), " |A1 - c|:", np.max(np.abs(A.sum(1) - c)),
      " |sum b - 1|:", abs(b.sum() - 1))
ph, Ph, err = {}, {}, 0.0
for t in all_trees(p):
    v = np.ones(s); vh = np.eye(s)[0]
    for ch in t:
        v = v * (A @ ph[ch]); vh = mul(vh, Ah @ Ph[ch])
    ph[t], Ph[t] = v, vh
    err = max(err, abs(b @ v - bh @ vh) / max(1, abs(b @ v)))
print("max relative difference of alpha over", len(ph), "trees:", err)
