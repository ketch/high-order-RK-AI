"""dbg_e.py FILE P K: details of test (e) (Corollary 4 with Q = t) for one k"""
import sys
sys.argv += []
import defects as D
from mpmath import mp, mpf
fn, P, k = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
A, b, n = D.load(fn); c = [mp.fsum(r) for r in A]
W = D.word_pairs(A, c, n, k); Ev, Fv = [], []
for kk in range(k + 1):
    V, K, ill = D.split(W[kk], n); Ev += V; Fv += K
E = D.span(Ev, n); F = D.span(Fv, n)
print('dim E', len(E), 'd', len(F))
beta = [b[i] * c[i] for i in range(n)]
for i in range(n):
    print(i + 1, mp.nstr(c[i], 5), mp.nstr(b[i], 3), mp.nstr(beta[i], 3), ' F-row max', mp.nstr(max(abs(x[i]) for x in F), 3))
# form on E restricted
M = mp.matrix(len(E), len(E))
for p in range(len(E)):
    for q in range(len(E)):
        M[p, q] = mp.fsum(beta[i] * E[p][i] * E[q][i] for i in range(n))
print('eig', [mp.nstr(e, 3) for e in mp.eigsy(M, eigvals_only=True)])
S = [i for i in range(n) if abs(beta[i]) > mpf(10) ** -60]
print('S', [i + 1 for i in S])
for name, B in (('E', E), ('F', F)):
    O = D.Ortho(len(S), mpf(10) ** -30)
    for x in B: O.add([x[i] for i in S])
    print(name, 'rank on S', len(O.B), 'gap', mp.nstr(O.acc, 3), mp.nstr(O.rej, 3))
    G = mp.matrix(len(O.B), len(O.B))
    for p in range(len(O.B)):
        for q in range(len(O.B)):
            G[p, q] = mp.fsum(beta[S[i]] * O.B[p][i] * O.B[q][i] for i in range(len(S)))
    print('  eig on projection', [mp.nstr(e, 3) for e in mp.eigsy(G, eigvals_only=True)])
for name, B in (('E', E), ('F', F), ('E+F', E + F)):
    Mx = mp.matrix([[x[i] for i in S] for x in B])
    sv = mp.svd_r(Mx, compute_uv=False)
    print(name, 'singular values of projection', [mp.nstr(s_, 3) for s_ in sv])
# is F inside E (full space)?
O = D.Ortho(n, mpf(10) ** -30)
for x in E: O.add(x)
res = []
for x in F:
    v = list(x)
    for w in O.B:
        d = mp.fdot(v, w); v = [a - d * bb for a, bb in zip(v, w)]
    res.append(mp.nstr(mp.sqrt(mp.fdot(v, v)), 3))
print('distance of F basis vectors from E', res)
