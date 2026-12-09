"""ends17.py FILE:p ...   [N]   Own code.  The dimension statements of ../../one_more/order17_32/NOTES.md, Section 2, in general form,
on stored methods of odd order p = 2q+1 (both ends), to see what fails for methods that exist.
 d_k = dim F_k;  Pi_k: polynomials P of degree <= k with P(C)eta in F_k (dim Pi_k = k+1+d_k-dim E_k);
 general form of 2.2:  Pi_(q+1) is contained in <tS>, S of degree q, orthogonal to degree < q for the weight t;
                       d_(q+1) <= n-d'_(q-1)-(q+2)+dim Pi_(q+1)        (' = other end)
 general form of 2.4:  hat-F_(q+1) is contained in Ann(E_(q-1)+<e>); if the dimensions agree,
                       dim T_(q-1)(s) = dim E_(q-1)-s+#(pivots of F'_(q+1) that are > n-s)."""
import sys
from mpmath import mp, mpf, matrix
mp.dps = 100
def load(fn):
    a = {}; b = {}
    for l in open(fn):
        w = l.split()
        if len(w) == 4 and w[0] == 'a': a[int(w[1])-1, int(w[2])-1] = mpf(w[3])
        if len(w) == 3 and w[0] == 'b': b[int(w[1])-1] = mpf(w[2])
    n = max(b)+1
    return n, [[a.get((i, j), mpf(0)) for j in range(n)] for i in range(n)], [b[i] for i in range(n)]
def reduce_(V, tol):
    """echelon form by first nonzero stage; returns [(pivot, column)]"""
    out = []; V = [[x/m for x in v] for v in V for m in [max(abs(x) for x in v)] if m > tol]
    for i in range(len(V[0]) if V else 0):
        if not V: break
        j = max(range(len(V)), key=lambda k: abs(V[k][i]))
        if abs(V[j][i]) < tol: continue
        p = V.pop(j); p = [x/p[i] for x in p]; out.append((i+1, p)); W = []
        for v in V:
            w = [x-v[i]*y for x, y in zip(v, p)]; w[i] = mpf(0); m = max(abs(x) for x in w)
            if m > tol: W.append([x/max(m, mpf(1)) for x in w])
        V = W
    return out
def spaces(A, c, eta, K, tol):
    n = len(c); mA = lambda v: [mp.fsum(A[i][j]*v[j] for j in range(i) if A[i][j] != 0) for i in range(n)]
    pw = [eta]
    for _ in range(K): pw.append([x*y for x, y in zip(c, pw[-1])])
    F = {1: []}
    for k in range(2, K+1):
        G = [v for _, v in F[k-1]]
        F[k] = reduce_(G+[mA(v) for v in G]+[[x*y for x, y in zip(c, v)] for v in G]+[[k*x-y for x, y in zip(mA(pw[k-1]), pw[k])]], tol)
    E = {k: reduce_([v for _, v in F[k]]+pw[:k+1], tol) for k in F}
    return F, E, pw
def tS(q):
    M = matrix(q, q); r = matrix(q, 1)                       # S = t^q+sum s_i t^i, int t S t^a = 0, a < q
    for a in range(q):
        for i in range(q): M[a, i] = mpf(1)/(a+i+2)
        r[a] = -mpf(1)/(a+q+2)
    return [mpf(0)]+list(mp.lu_solve(M, r))+[mpf(1)]
for arg in sys.argv[1:]:
    fn, p = arg.rsplit(':', 1); p = int(p); q = (p-1)//2; n, A, b = load(fn); c = [mp.fsum(r) for r in A]
    h = max(abs(mp.fsum(b[i]*A[i][j] for i in range(n))-b[j]*(1-c[j])) for j in range(n)); tol = mpf(10)**-25
    L = (A, c, [mpf(1)]*n); R = ([[A[n-1-j][n-1-i] for j in range(n)] for i in range(n)], [1-x for x in reversed(c)], list(reversed(b)))
    res = [spaces(*x, q+1, tol) for x in (L, R)]; print('%s: n = %d, p = %d, |bA-b(1-C)| = %s' % (fn.split('/')[-1], n, p, mp.nstr(h, 2)))
    for s in (0, 1):
        F, E, pw = res[s]; F2, E2, _ = res[1-s]; d = {k: len(F[k]) for k in F}
        Pi = {k: k+1+d[k]-len(E[k]) for k in F}; P = tS(q); y = [mp.fsum(P[j]*pw[j][i] for j in range(q+2)) for i in range(n)]
        inF = len(reduce_([v for _, v in F[q+1]]+[y], tol)) == d[q+1]
        print(' ', ['left ', 'right'][s], 'd_2.. =', [d[k] for k in range(2, q+2)], ' dim Pi_k =', [Pi[k] for k in range(2, q+2)], ' tS(C)eta in F_%d:' % (q+1), inF, ' bound for d_%d:' % (q+1), n-len(F2[q-1])-(q+2)+Pi[q+1])
        assert (Pi[q+1] == 1) == inF and Pi[q+1] <= 1 and all(Pi[k] == 0 for k in range(2, q+1)) and d[q+1] <= n-len(F2[q-1])-(q+2)+Pi[q+1]
        print('        pivots of F_%d:' % q, [i for i, _ in F[q]], ' of F_%d:' % (q+1), [i for i, _ in F[q+1]])
        T = [sum(1 for i, _ in E[q-1] if i > m) for m in range(n+1)]; full = n-len(E[q-1])-1 == len(F2[q+1])
        pred = [len(E[q-1])-m+sum(1 for i, _ in F2[q+1] if i > n-m) for m in range(n)]
        print('        dim T_%d(s), s = 0..: ' % (q-1), T[:n], ' hat-F_%d = Ann(E_%d+e):' % (q+1, q-1), full, (' formula agrees: %s' % (pred == T[:n])) if full else '')
