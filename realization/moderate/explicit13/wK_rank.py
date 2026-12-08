"""Exact dimension [X, examples] of omega P_(w-1) + omega' (s-x_w) P_(w-1) (NOTES.md, Section 3); omega = product of (s - root) over the marks (with the node 0) and x_(w+1), .., x_I: degree K+2-w. It is P_(K+1) (dimension K+2) if 2w >= K+2. python3 wK_rank.py"""
from fractions import Fraction as F
import random
def mul(p, q):
    r = [F(0)]*(len(p)+len(q)-1)
    for i, a in enumerate(p):
        for j, b in enumerate(q): r[i+j] += a*b
    return r
def rank(M):
    M = [r[:] for r in M]; k = 0
    for c in range(len(M[0])):
        p = next((i for i in range(k, len(M)) if M[i][c]), None)
        if p is None: continue
        M[k], M[p] = M[p], M[k]
        for i in range(k+1, len(M)):
            if M[i][c]: f = M[i][c]/M[k][c]; M[i] = [a-f*b for a, b in zip(M[i], M[k])]
        k += 1
    return k
def dim(K, w, coin=False):
    rt = [F(x, 97) for x in random.sample(range(1, 150), K+3-w)]; xw = rt.pop(); xw = rt[0] if coin else xw; om = [F(1)]
    for r in rt: om = mul(om, [-r, F(1)])
    d = [i*c for i, c in enumerate(om)][1:]; a = mul(d, [-xw, F(1)]); return rank([[F(0)]*i+p+[F(0)]*(K+2-len(p)-i) for p in (om, a) for i in range(w)])
random.seed(1)
for K, w in ((11, 6), (12, 6), (12, 7), (13, 7), (13, 8), (14, 7), (14, 8)): print("K %d w %d: dimension %d of %d, with x_w = a root of omega %d" % (K, w, dim(K, w), K+2, dim(K, w, True)))
