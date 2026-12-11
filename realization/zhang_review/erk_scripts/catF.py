"""Caterpillar spaces of the project (FINDINGS 49): F_k = {phi(w) combos with polynomial zero}, words in X(=A/J), Y(=C/t), |w|<=k.
dim F_k = rank[Phi; P] - rank P. Usage: python3 catF.py FILE S KMAX"""
import sys, mpmath as mp
from fractions import Fraction as Fr
mp.mp.dps = 80
f, S, K = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
A = [[mp.mpf(0)]*S for _ in range(S)]
for l in open(f):
    w = l.split()
    if w and w[0] == 'a': A[int(w[1])-1][int(w[2])-1] = mp.mpf(w[3])
c = [sum(r) for r in A]
# words built right to left: w = Z v ; phi(Zv) = Z phi(v); poly: X -> J, Y -> t*
words = [([mp.mpf(1)]*S, [Fr(1)])]
layers = [words]
for k in range(1, K+1):
    new = []
    for v, p in layers[-1]:
        new.append(([sum(A[i][j]*v[j] for j in range(i)) for i in range(S)], [Fr(0)] + [p[d]/(d+1) for d in range(len(p))]))
        new.append(([c[i]*v[i] for i in range(S)], [Fr(0)] + p))
    layers.append(new)
def rank(cols, n):
    G = mp.zeros(n, n)
    for v in cols:
        for i in range(n):
            if v[i] == 0: continue
            for j in range(n): G[i, j] += v[i]*v[j]
    ev = sorted([abs(x) for x in mp.eigsy(G)[0]], reverse=True)
    return sum(1 for x in ev if x > mp.mpf(10)**-50*ev[0])
prev = None
for k in range(K+1):
    allw = [w for L in layers[:k+1] for w in L]
    cols = [v + [mp.mpf(q.numerator)/q.denominator for q in p] + [mp.mpf(0)]*(K+1-len(p)) for v, p in allw]
    rP = rank([[mp.mpf(q.numerator)/q.denominator for q in p] + [mp.mpf(0)]*(K+1-len(p)) for v, p in allw], K+1)
    rPhi = rank([v for v, p in allw], S)
    fk = rank(cols, S+K+1) - rP
    print(f'k={k}: dim E_k(caterpillar) = {rPhi}, dim F_k = {fk}' + (f', growth {fk-prev}' if prev is not None else ''))
    prev = fk
