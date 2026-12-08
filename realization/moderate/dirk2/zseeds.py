# Contains material from D. K. Zhang's RKResearch (Apache License 2.0), modified here; see THIRD_PARTY.md.
"""Linear seeds used in the reflected blocks of D. K. Zhang's DIRK methods of orders 17 to 20.
Re-implemented here from the formulas in his file
 ai-generated/lower-bounds/conditional/dirk_raw_null_reciprocity_actual_three_grid_reverse_ranks_replay_20261124.md
(his program was read, not run).  Floating point."""
import numpy as np
from math import factorial
def qw(x):
    n = len(x); V = np.vander(x, n, increasing=True).T
    return np.linalg.solve(V, 1/np.arange(1, n+1))
def divdif(z, idx):
    v = np.zeros(len(z))
    for i in idx: v[i] = 1/np.prod([z[i]-z[j] for j in idx if j != i])
    return v
def word8(x, complete=True):
    """8 stages, nodes x (x0 = 0, x7 = 1); order 8 for linear problems if the returned defect vanishes"""
    x = np.asarray(x, float); y = 1-x; w = qw(x); n = 8
    u = np.array([1/(w[i]*np.prod([x[i]-x[j] for j in range(n) if j != i])) for i in range(n)])
    rho = w*u*u*x*y; mo = [rho@x**k for k in range(4)]
    q0, q1 = np.linalg.solve([[mo[0], mo[1]], [mo[1], mo[2]]], [-mo[2], -mo[3]])
    root = (-q1+np.sqrt(q1*q1-4*q0))/2; R = -q1-root
    h = u*x*(x-root); k = u*y*(x-R)
    h = h*x[1]**3/(6*h[1]); k = k*y[6]**3/(6*k[6])
    B = np.zeros((8, 8))
    for i in range(1, 5):
        m = min(i+1, 3); f = np.array([x[i], x[i]**2/2, x[i]**3/3+h[i]])[:m]
        B[i, :m] = w[i]*np.linalg.solve(np.vander(x[:m], m, increasing=True).T, f)
    for j in range(8):
        st = max(5, j); m = 8-st; z = y[j]
        f = np.array([z, z**2/2, z**3/3+k[j]])[:m]
        rhs = [w[j]*f[l]-sum(B[i, j]*y[i]**l for i in range(5)) for l in range(m)]
        B[st:, j] = np.linalg.solve(np.vander(y[st:], m, increasing=True).T, rhs)
    U3, U4 = divdif(y, [3, 4, 5, 6]), divdif(y, [4, 5, 6, 7]); V0, V1 = divdif(x, [0, 1, 2, 3]), divdif(x, [1, 2, 3, 4])
    X3, Y3 = x**3, y**3; a, b = U4@k, V0@h
    Dg = a*b/1120-(a*Y3-k)@B@(b*X3-h)
    dirs = [(U3, V0), (U4, V0), (U4, V1)]; fs = [(Y3, X3, 1/1120), (k, X3, 0), (Y3, h, 0)]
    M = [[(v@p)*(q@z) for p, q in dirs] for v, z, t in fs]; rh = [t-v@B@z for v, z, t in fs]
    for cc, (p, q) in zip(np.linalg.solve(M, rh), dirs): B += cc*np.tril(np.outer(p, q))
    return Dg, B/w[:, None], w
def linear_order(A, b, tol=1e-8, top=12):
    c = A.sum(1); X = np.ones((1, len(b)))
    for j in range(top):
        if np.abs((j+1)*(X@b)-1).max() > tol: return j
        X = np.concatenate([(j+1)*X@A.T, X*c]) if j else X*c
    return top
if __name__ == '__main__':
    from core import lobatto_inner
    from scipy.special import jacobi
    from scipy.optimize import brentq
    # Zhang's normalization of J_K: value coefficients binom(K+1,k+1) binom(K+2+k,k)(-1)^(K-k) in x = K+1 at x=1, as jacobi(K,1,1)
    for K, gg, lam0 in [(8, [4, 5, 2, 3, 6, 1], .102221542), (9, [4, 3, 2, 7, 1, 6], -.038521771)]:
        def grid(l):
            Y = lobatto_inner(K, (l,)); return np.array([0, *[Y[i]/Y[K-1] for i in gg], 1.])
        g = lambda l: word8(grid(l))[0]
        l = brentq(g, lam0-1e-5, lam0+1e-5, xtol=1e-16); Dg, A, w = word8(grid(l))
        print(K, l, Dg, 'linear order', linear_order(A, w), 'upper part', np.abs(np.triu(A, 1)).max(), 'c', np.round(A.sum(1), 5))
        from seed import Seed
        S = Seed(8, 8, zero_diag=()); x = np.concatenate([A[S.I, S.J], w]); print('family (dim, rank on nodes, sv gap)', S.analyze(x), 'diag', np.round(np.diag(A), 4), np.round(w, 4))

Z33 = [float(v) for v in """0.53985861754638220 0.46924240285891600 0.02983183025608608 0.09593251727371883 0.18744859378494294 0.28961771754894117
0.40150053609743352 0.53052379323478571 0.66634477020171357 0.79300945603420869 0.89711807426515788 0.96844969375849721 0.00255874192351837
0.00836179970055865 0.07943361973634294 0.00172684693438827 0.01107470773677644 -0.00709419634527868 -0.00645338942749344 -0.04389730565953646
0.04816182711571541 0.00726429962035409 -0.00913806848695893 0.03246662313599425 0.03279325286530960 0.03679654276824160 0.02004400071245786
0.00994654872920315 0.07382171925450416 0.04021452526996824 -0.00761177026981300 0.07935028864706670 0.01367685137628403""".split()]
def word9(v=Z33):
    """10 stages, order 9 for linear problems, from Zhang's 33 numbers (2 mesh parameters, 10 nodes, 21 entries)"""
    Y = np.array(v[2:12]); scope = [1, 2, 4, 6, 7, 8]; perm = [0, 3, 5, 4, 2, 1]
    sub = np.array([0, *[Y[i]/Y[9] for i in scope], 1.]); w = qw(sub); x = np.array([sub[i+1] for i in perm]); y = 1-x
    W = np.array([w[i+1] for i in perm]); a, b = sub[5], 1-sub[3]; B = np.zeros((6, 6)); B[np.tril_indices(6)] = v[12:]
    S = B/W[:, None]; idx = perm.index(2); ww = np.array([w[7], W[idx]/2, *[W[j]/2 if j == idx else W[j] for j in range(6)]])
    gp = lambda u, t, a: u[0]+t*(u[1]-u[0])/a; gj = lambda u, t, a: t*(u[0]+t*(u[1]-u[0])/(2*a))
    L = np.zeros((8, 8)); L[1, :2] = b/2
    for i in range(6):
        for j in range(8):
            u = np.eye(8)[j]; site = np.array([(u[n+2]+u[1])/2 if n == idx else u[n+2] for n in range(6)])
            t = gj(u, y[i], b)+S[i]@(site-np.array([gp(u, yy, b) for yy in y]))
            L[i+2, j] = 2*t-L[1, j] if i == idx else t
    yy = np.array([0, b, *y]); XX = 1-yy[::-1]
    T = np.array([[ww[7-j]*L[7-j, 7-i]/ww[7-i] for j in range(8)] for i in range(8)])
    A = np.zeros((10, 10)); A[1, :2] = a/2; A[2:, 2:] = T
    for i in range(8):
        for j in range(2):
            u = np.eye(2)[j]; A[i+2, j] = gj(u, XX[i], a)-T[i]@np.array([gp(u, t, a) for t in XX])
    return A, np.array([w[0], 0, *ww[::-1]]), Y, sub
