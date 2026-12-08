"""check_T.py FILE STAGES NZ K : the tree equations from the tableau alone (150 digits): t = live part of F_(K-1) (dimension 1 modulo K^Z), x_a = live part of F_K (Z = stages 2..NZ+1).
Prints dimensions, (sum b t x_a)/(sum |b t x_a|) for the basis x_a that is the identity on the first live stages, and (sum b t^2)/(sum |b| t^2).  47 stages, order 22: NZ = 15, K = 11."""
import sys
from mpmath import mp, mpf, nstr
mp.dps = 150; f, n, nz, K = sys.argv[1], *map(int, sys.argv[2:5]); tol = mpf(10)**-60
A = [[mpf(0)]*n for _ in range(n)]; b = [mpf(0)]*n
for l in open(f):
    w = l.split()
    if w and w[0] == 'a': A[int(w[1])-1][int(w[2])-1] = mpf(w[3])
    if w and w[0] == 'b': b[int(w[1])-1] = mpf(w[2])
c = [sum(r) for r in A]; live = [i for i in range(n) if not 1 <= i <= nz]; mul = lambda v: [sum(A[i][j]*v[j] for j in range(i+1) if v[j]) for i in range(n)]
def echelon(V, idx):
    """reduced echelon basis of the span of V, pivots chosen in the order idx"""
    R = []; V = [[x/max(abs(y) for y in v) for x in v] for v in V if any(v)]
    for p in idx:
        if not V: break
        i = max(range(len(V)), key=lambda i: abs(V[i][p])); q = V[i][p]
        if abs(q) < tol: continue
        r = [x/q for x in V.pop(i)]; V = [[x-v[p]*y for x, y in zip(v, r)] for v in V]; R = [([x-v[p]*y for x, y in zip(v, r)], k) for v, k in R]; R.append((r, p))
        V = [v for v in V if max(abs(x) for x in v) > tol]
    return R
one = [mpf(1)]*n; F = []; L = {}
for k in range(1, K+1):
    ck = [x**(k-1) for x in c]; G = [[k*x-y*z for x, y, z in zip(mul(ck), ck, c)]]+[v for v, _ in F]+[mul(v) for v, _ in F]+[[x*y for x, y in zip(c, v)] for v, _ in F]
    G = [[x if abs(x) > mpf(10)**-75*max(abs(y) for y in v) else mpf(0) for x in v] for v in G if max(abs(y) for y in v) > mpf(10)**-70]; F = echelon(G, list(range(n))); L[k] = echelon([[v[i] if i in live else mpf(0) for i in range(n)] for v, _ in F], live)
    print(k, 'dim', len(F), 'live dim', len(L[k]))
t = L[K-1][0][0]
for x, p in L[K]: s = [b[i]*t[i]*x[i] for i in live]; print('x with pivot at stage', p+1, nstr(sum(s)/sum(map(abs, s)), 5))
s = [b[i]*t[i]**2 for i in live]; print('t^2', nstr(sum(s)/sum(map(abs, s)), 5))
