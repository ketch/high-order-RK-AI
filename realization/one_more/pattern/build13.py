"""Refine a solution of the 9 equations (symmetric case: 6 equations, 8 parameters) in high precision, build the two halves stage by stage, join them by a linear
solve, and write the 22-stage tableau.   python3 build13.py seed index out.txt"""
import sys, numpy as np, mpmath as mp
import join13np as Q
import resid as Z
from resid import dot, null, orth
from scipy.optimize import least_squares
mp.mp.dps = 80
W = [[mp.mpf(float(x)) for x in r] for r in Q.W]
def left(th):
    c, x6, x7, x8, s8, x10, x11, s11 = th; o = Z.Opening(6, c)
    def mv(j, x, w):
        U = o.U[j]; M = [[dot(r, v) for v in U] for r in o.mat(j, x)] if o.U[j-1] else []
        N = orth(null(M, len(U))) if M else [[mp.mpf(int(a == b)) for a in range(len(U))] for b in range(len(U))]
        uw = [dot(v, w[:j]) for v in U]; co = [mp.fsum(dot(n, uw)*n[i] for n in N) for i in range(len(U))]
        o.cut(j, x, [mp.fsum(q*v[i] for q, v in zip(co, U)) for i in range(j)])
    mix = lambda s: [mp.cos(s)*a+mp.sin(s)*b for a, b in zip(W[0], W[1])]
    mv(4, x6, W[0]); mv(5, x7, W[0]); mv(5, x8, mix(s8)); x9 = o.newroot(6, [mp.mpf(0), x8]); mv(6, x9, W[0]); mv(6, x10, W[0]); mv(6, x11, mix(s11)); return o
G = [[mp.beta(i+1, j+1) for j in range(1, 7)] for i in range(1, 7)]
def res(th):
    L = left(th).U[6]; R = L; GL = [[dot(G[i], f) for i in range(6)] for f in L]
    return [dot(R[a], GL[b]) for a in range(3) for b in range(a+1)]
def refine(th):
    for k in range(12):
        r = res(th); nr = max(map(abs, r)); print('  refine', k, mp.nstr(nr, 3), flush=True)
        if nr < mp.mpf(10)**(-60): return th
        h = mp.mpf(10)**(-25); Jm = mp.matrix(6, 8)
        for j in range(8):
            t2 = list(th); t2[j] += h; r2 = res(t2)
            for i in range(6): Jm[i, j] = (r2[i]-r[i])/h
        d = Jm.T*mp.lu_solve(Jm*Jm.T, -mp.matrix(r)); th = [a+b for a, b in zip(th, d)]
    raise RuntimeError('no convergence')
class Sys:
    """stages built from (order, node, functional); rows kept with their order and functional on P_j (index 0..j)"""
    def __init__(s): s.A = [[]]; s.c = [mp.mpf(0)]; s.rows = [(99, [mp.mpf(1)], [mp.mpf(1)]+[mp.mpf(0)]*12)]
    def find(s, j, f, forbid=None):
        """row of order j with functional f on P_j, vanishing at stages with node forbid; minimum norm in the coefficients"""
        R = [(r, nu) for o, r, nu in s.rows if o >= j]; n = len(s.c); eq = [[nu[i] for _, nu in R] for i in range(j+1)]; rhs = list(f)
        for k in range(n):
            if forbid is not None and abs(s.c[k]-forbid) < 1e-30: eq.append([r[k] if k < len(r) else mp.mpf(0) for r, _ in R]); rhs.append(mp.mpf(0))
        m = len(R); E, piv = Z.rref([e+[b] for e, b in zip(eq, rhs)], m); 
        M = mp.matrix([e[:m] for e in E]); y = M.T*mp.lu_solve(M*M.T, mp.matrix([e[m] for e in E]))
        err = max(abs(dot(e, list(y))-b) for e, b in zip(eq, rhs)); assert err < mp.mpf(10)**(-45), ('no row', j, err)
        return [mp.fsum(y[i]*(R[i][0][k] if k < len(R[i][0]) else 0) for i in range(m)) for k in range(n)]
    def stage(s, j, x, nu, nu0):
        """nu on t^1..t^j, nu0 = nu(1)"""
        f = [nu0]+list(nu); n = len(s.c); g = s.find(j-1, [f[i+1]/(i+1) for i in range(j)]); a = s.find(j-1, [x*f[i]-f[i+1] for i in range(j)], x)
        at = [mp.mpf(0) if abs(a[k]) < mp.mpf(10)**(-45) else a[k]/(s.c[k]-x) for k in range(n)]; z = f[0]+mp.fsum(at); assert abs(z) > 1e-8
        new = [(g[k]+mp.fsum(at[i]*s.A[i][k] for i in range(k+1, n)))/z for k in range(n)]; assert abs(mp.fsum(new)-x) < mp.mpf(10)**(-45)
        s.A.append(new); s.A = [r+[mp.mpf(0)]*(n+1-len(r)) for r in s.A]; s.c.append(x)
        s.rows = [(o, r+[mp.mpf(0)]*(n+1-len(r)), v) for o, r, v in s.rows]+[(j, [-q for q in at]+[z], f+[mp.mpf(0)]*(13-len(f)))]
def half(o, c2):
    S = Sys(); c = o.c; S.stage(1, c2, [c2], mp.mpf(1)); S.stage(2, c/2, [c/2, c*c/4], mp.mpf(1))
    for j, x, nu in o.log[1:]:
        k = mp.mpf(1)/max(map(abs, nu)); nu = [k*q for q in nu]
        if j == 3 or (j == 4 and x == c): S.stage(j, x, nu, k*(c if j == 3 else 1))
        else: S.stage(j, x, nu, mp.mpf('0.37'))
    return S
def join(S1, S2, p):
    """leading block S1, trailing block reflection of S2; solve the linear equations for A21, z2, b1 (rows of weights 1 on part 2)"""
    n1, n2 = len(S1.c), len(S2.c); A1, c1 = S1.A, S1.c; A2 = [[S2.A[n2-1-j][n2-1-i] for j in range(n2)] for i in range(n2)]; c2 = [1-x for x in reversed(S2.c)]
    assert min(abs(x-y) for x in c1 for y in c2) > 1e-6, 'common node'
    mv = lambda A, v: [mp.fsum(a*x for a, x in zip(r, v)) for r in A]; vm = lambda v, A: [mp.fsum(v[i]*A[i][j] for i in range(len(v))) for j in range(len(v))]
    import itertools
    col = {'': [mp.mpf(1)]*n1}; row = {'': [mp.mpf(1)]*n2}; pol = {'': [mp.mpf(1)]}; ws = ['']
    for L in range(1, p):
        for w in map(''.join, itertools.product('AC', repeat=L)):
            col[w] = mv(A1, col[w[1:]]) if w[0] == 'A' else [x*y for x, y in zip(c1, col[w[1:]])]
            row[w] = vm(row[w[:-1]], A2) if w[-1] == 'A' else [x*y for x, y in zip(c2, row[w[:-1]])]
            q = pol[w[1:]]; pol[w] = [mp.mpf(0)]+([a/(i+1) for i, a in enumerate(q)] if w[0] == 'A' else q); ws.append(w)
    N = n1*n2+n2+n1; E = np.zeros((len(ws), N)); rhs = np.zeros(len(ws))
    def eq(w):
        M = [mp.mpf(0)]*(n1*n2)
        for i, l in enumerate(w):
            if l == 'A':
                r, q = row[w[:i]], col[w[i+1:]]
                for a in range(n2):
                    for d in range(n1): M[a*n1+d] += r[a]*q[d]
        return M+list(row[w])+list(col[w]), mp.fsum(a/(i+1) for i, a in enumerate(pol[w]))
    return eq, ws, N, A1, A2, c1, c2
if __name__ == '__main__':
    seed, idx, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]; rng = np.random.default_rng(seed)
    for k in range(idx+1):
        t0 = np.concatenate([rng.uniform(.05, .95, 4), rng.uniform(0, 3.14, 1), rng.uniform(.05, .95, 2), rng.uniform(0, 3.14, 1)]); rng.uniform(size=8)
    s = least_squares(lambda y: Q.res(np.concatenate([y, y])), t0, method='trf', x_scale=.1, max_nfev=300); print('double precision residual', abs(s.fun).max())
    th = refine([mp.mpf(float(x)) for x in s.x]); o = left(th)
    print('dims U_1..U_6', [len(o.U[j]) for j in range(1, 7)], 'theta', [mp.nstr(x, 12) for x in th]); S = half(o, mp.mpf('0.31'))
    print('half: nodes', [mp.nstr(x, 8) for x in S.c], 'max |a|', mp.nstr(max(abs(x) for r in S.A for x in r), 5))
    import pickle; pickle.dump((S.A, S.c, th), open('tmp/half13.pkl', 'wb'))
