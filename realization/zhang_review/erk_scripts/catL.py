"""Backward (row) pure spaces L_t: rows b*w(A,C) (|w|<=t) whose kernel is zero; kernel: b->1, right*A: k->int_s^1 k, right*C: k->s k.
dim L_t = rank[rows; kernels] - rank[kernels]. Usage: python3 catL.py FILE S TMAX"""
import sys, mpmath as mp
from fractions import Fraction as Fr
mp.mp.dps = 80
f, S, T = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
A = [[mp.mpf(0)]*S for _ in range(S)]; b = [mp.mpf(0)]*S
for l in open(f):
    w = l.split()
    if w and w[0] == 'a': A[int(w[1])-1][int(w[2])-1] = mp.mpf(w[3])
    if w and w[0] == 'b': b[int(w[1])-1] = mp.mpf(w[2])
c = [sum(r) for r in A]
def intS1(p):  # int_s^1 of polynomial p (coeff list) -> polynomial in s
    P = [Fr(0)] + [p[d]/(d+1) for d in range(len(p))]   # antiderivative from 0
    tot = sum(P); return [tot - P[0]] + [-x for x in P[1:]]
layers = [[(b[:], [Fr(1)])]]
for t in range(1, T+1):
    new = []
    for r, k in layers[-1]:
        new.append(([sum(r[i]*A[i][j] for i in range(S)) for j in range(S)], intS1(k)))
        new.append(([r[j]*c[j] for j in range(S)], [Fr(0)] + k))
    layers.append(new)
def rank(cols, n):
    G = mp.zeros(n, n)
    for v in cols:
        for i in range(n):
            if v[i] == 0: continue
            for j in range(n): G[i, j] += v[i]*v[j]
    ev = sorted([abs(x) for x in mp.eigsy(G)[0]], reverse=True)
    return sum(1 for x in ev if x > mp.mpf(10)**-50*ev[0])
cv = lambda k: [mp.mpf(q.numerator)/q.denominator for q in k] + [mp.mpf(0)]*(T+2-len(k))
for t in range(T+1):
    allw = [w for L in layers[:t+1] for w in L]
    rk = rank([cv(k) for r, k in allw], T+2)
    lt = rank([r + cv(k) for r, k in allw], S+T+2) - rk
    print(f't={t}: dim L_t (word rows with zero kernel) = {lt}')
