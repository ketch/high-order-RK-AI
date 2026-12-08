"""Theorem 2: exact-size grids, positive weights by linear programming (double precision), order conditions of the resulting methods.
Also the elementary inequalities in the bound for N(p), and Bernstein's inequality in L^1 from M. Riesz's formula. Proofs: CHECK.md.
usage: python3 theorem2_test.py"""
import numpy as np, math
from scipy.optimize import linprog
from rk import BY, dens, size
# log cos u = log1p(-2 sin^2(u/2)); the plain formula loses too many digits for m above about 1000 (cancellation in log cos)
K = lambda m: math.ceil(math.log(math.sin(1/(2*m))) / math.log1p(-2*math.sin(1/(8*m))**2))
Nst = lambda p: 1 + sum(K(m) for m in range(2, p + 1))
print('N(p), p = 2..5:', [Nst(p) for p in range(2, 6)]); tot = 1; worst = 0
for p in range(2, 20001):
    tot += K(p); bd = 32/3*(p+1)**3*math.log(2*p) + 3*p; worst = max(worst, tot/bd); assert tot <= bd and K(p) <= 32*p*p*math.log(2*p) + 3
print('largest N(p)/bound for p <= 20000:', round(worst, 4))
# Riesz: T'(0) = sum (-1)^(k+1) lam_k T(theta_k), theta_k = (2k-1)pi/(2n), lam_k = 1/(4n sin^2(theta_k/2)), sum lam_k = n
for n in range(1, 30):
    th = (2*np.arange(1, 2*n+1) - 1)*np.pi/(2*n); lam = 1/(4*n*np.sin(th/2)**2); sg = (-1.0)**np.arange(2*n)
    assert abs(lam.sum() - n) < 1e-9*n
    for j in range(n+1): assert abs((sg*lam*np.sin(j*th)).sum() - j) < 1e-8*n and abs((sg*lam*np.cos(j*th)).sum()) < 1e-8*n
def weights(S, x, n):
    """nonnegative weights on the nodes S, exact on [0,x] for degree n; Chebyshev basis; a vertex solution"""
    y = 2*np.asarray(S)/x - 1; V = np.polynomial.chebyshev.chebvander(y, n).T
    r = np.array([x/2*(0 if j % 2 else 2/(1 - j*j)) for j in range(n+1)])
    res = linprog(np.zeros(len(S)), A_eq=V*1.0, b_eq=r/x, bounds=(0, None), method='highs-ds')
    return (res.x*x, np.abs(V@res.x - r/x).max()) if res.status == 0 else (None, None)
for p in (2, 3, 4):
    nodes = []; grp = []; x = 1.0      # from the top down: group p-1 ends one step below 1
    for q in range(p-1, 0, -1):
        for _ in range(K(q+1)): x *= math.cos(1/(4*(q+1)))**2; nodes.append(x); grp.append(q)
    nodes = np.array(nodes[::-1] + [1.0]); grp = np.array(grp[::-1] + [p]); M = len(nodes); assert M == Nst(p)      # stage 1 + nodes, with the output in place of one
    A = np.zeros((M+1, M)); A[:, 0] = 0; c = np.concatenate([[0], nodes[:-1]]); err = 0
    for i in range(1, M+1):
        q, x = grp[i-1], nodes[i-1]
        if q == 1: A[i, 0] = x; continue
        idx = [0] + [j for j in range(1, i) if grp[j-1] >= q-1]; w, e = weights(c[idx], x, q-1); assert w is not None and w.min() >= 0; A[i, idx] = w; err = max(err, e)
    b = A[M]; A = A[:M]; mem = {(): np.ones(M)}; assert np.abs(np.triu(A)).max() == 0
    def Phi(t):
        if t not in mem:
            f = np.ones(M)
            for u in t: f = f*(A@Phi(u))
            mem[t] = f
        return mem[t]
    res = {n: max(abs(dens(t)*b@Phi(t) - 1) for t in BY[n]) for n in range(1, p+2)}
    print(f'p {p}: {M} stages, smallest nonzero node {c[1]:.1e}, entries >= 0, largest residual up to order p {max(res[n] for n in range(1, p+1)):.1e}, at order p+1 {res[p+1]:.1e}')
# control: Lemma 2 cannot hold with gaps much larger than in the hypothesis: least uniform number of cells in theta
for n in (4, 8, 12):
    for M in range(2, 10*n):
        th = (np.arange(M) + .5)*np.pi/M; w, _ = weights(np.sin(th/2)**2, 1.0, n)
        if w is not None: break
    print(f'degree {n}: midpoints of M equal cells in theta carry a positive formula first at M = {M}; Lemma 2 guarantees M = {math.ceil(np.pi*(n+1))}')
