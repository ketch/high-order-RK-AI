"""All rooted trees for a tableau given by decimals, at any order: python3 forest_random.py FILE STAGES ORDER [SEED] [DIGITS]
For a forest with k vertices let v be the product of the stage vectors of its trees and kappa the product of their 1/gamma
(empty forest: v = 1, kappa = 1). The condition of the tree obtained by adding a root is b.v = kappa/(k+1).
F_k = span of the pairs (v, kappa) for k vertices; T_k = {(Av, kappa/k) : (v, kappa) in F_(k-1)} = span of the trees with k vertices;
F_k = sum over i = 1..k of T_i F_(k-i) (products taken by entries). The conditions are linear on F_k, whose dimension is at most STAGES+1.
So it is enough to test M = STAGES+8 generic elements of F_k. They are formed as sums of products of random elements of the factors;
M generic elements span F_k with probability one. No rank decisions are needed. Numerical evidence, not a proof."""
import sys, random
from mpmath import mp, mpf, fdot, nstr
f, n, p = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); random.seed(int(sys.argv[4]) if len(sys.argv) > 4 else 1); mp.dps = int(sys.argv[5]) if len(sys.argv) > 5 else 130
A = [{} for _ in range(n)]; b = [mpf(0)]*n
for l in open(f):
    w = l.split()
    if not w or w[0] not in 'ab': continue
    if w[0] == 'a':
        i, j = int(w[1])-1, int(w[2])-1; assert 0 <= j <= i < n
        if mpf(w[3]): A[i][j] = mpf(w[3])
    else: b[int(w[1])-1] = mpf(w[2])
A = [(list(r.keys()), list(r.values())) for r in A]
R = lambda: mpf(random.randrange(-10**9, 10**9))/10**9
M = n+8; F = [[[mpf(1)]*(n+1)]]; T = [None]; bad = None; out = []
def comb(S):
    """random combination of few random elements of the list S"""
    L = random.sample(S, min(3, len(S))); c = [R() for _ in L]
    return [fdot(c, x) for x in zip(*L)]
for k in range(p+1):
    worst = mpf(0)
    for v in F[k]:
        s = [x*y for x, y in zip(b, v)]; size = max(max(abs(x) for x in s), abs(v[n]), mpf(10)**-200)
        worst = max(worst, abs((k+1)*mp.fsum(s)-v[n])/size)
    out.append(nstr(worst, 2))
    if k == p: break
    T.append([[fdot(zip(a, [v[j] for j in J])) for J, a in A]+[v[n]/(k+1)] for v in F[k]])
    G = []
    for _ in range(M):
        g = [mpf(0)]*(n+1)
        for i in range(1, k+2):
            t, u, c = comb(T[i]), comb(F[k+1-i]), R()
            g = [x+c*y*z for x, y, z in zip(g, t, u)]
        m = max(abs(x) for x in g); G.append([x/m for x in g])
    F.append(G)
print('largest relative defects at orders 1..%d:' % (p+1), *out)
