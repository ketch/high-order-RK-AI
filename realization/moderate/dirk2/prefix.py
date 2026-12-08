"""First block of the new methods: seed of classical order P (here 10, 11 stages) on [0,1], endpoint stage, steers, targets.

Functionals on polynomials in the normalized variable (seed interval [0,1]).  Known rows of order j from the seed:
E0, E1 and int t^i, i <= P-1-j.  Every added stage s has node x_s, diagonal kappa_s, and a row r_s = delta_s - m_s of
order o_s, m_s supported on earlier ADDED stages (these have small errors, so the rows are good in the nonlinear sense):
  (S1) m_s(C - x_s) is a combination of rows r_i of order >= o_s-1;
  (S2) the functional F_s o (J - kappa_s) on P_{o_s-1} is a combination of the available rows of order o_s-1.
F_s(f) = f(x_s) - sum m_s,i f(x_i).  Targets: m_s = 0 (evaluation) at prescribed nodes.
plan: list of orders of the steers; then the targets have order k+1.   Unknowns: nodes of the steers, kappas, coefficients in (S1)."""
import numpy as np
class Prefix:
    def __init__(self, P, steers, k, targets):
        self.P, self.o, self.k, self.y = P, list(steers), k, np.array(targets); self.ns = len(steers); self.nt = len(targets)
        self.good = [[i for i in range(s) if self.o[i] >= self.o[s]-1] for s in range(self.ns)]
        self.ix = []; N = 0
        for s in range(self.ns): self.ix.append((N, N+1, N+2, N+2+len(self.good[s]))); N += 2+len(self.good[s])
        self.N = N+self.nt; self.ky = N
    def E(self, x, m): return np.array([x**j for j in range(m)])
    def I(self, x, m, q=0): return np.array([x**(j+q+1)/(j+q+1) for j in range(m)])
    def known(self, o):
        one = self.y[0]*0+1; return [self.E(one*0, o+1), self.E(one, o+1)]+[self.I(one, o+1, q) for q in range(self.P-o)]
    def rows(self, x):
        """m_s as rows over the added stages, and the nodes"""
        n = self.ns+self.nt; X = [x[self.ix[s][0]] for s in range(self.ns)]+list(self.y); M = np.zeros((n, n), dtype=x.dtype)
        R = np.eye(n, dtype=x.dtype)*(x[0]*0+1) if x.dtype == object else np.eye(n)
        for s in range(self.ns):
            be = x[self.ix[s][2]:self.ix[s][3]]
            mp_ = sum((be[a]*R[i] for a, i in enumerate(self.good[s])), R[0]*0)     # = m'(up to sign), order o_s-1
            for j in range(s): M[s, j] = mp_[j]/(X[j]-X[s])
            R[s] = R[s]-M[s]
        return M, np.array(X), R
    def fun(self, x, F, J, m, s, X, M):
        e = lambda t: self.E(t, m); i = lambda t: self.I(t, m)
        return (e(X[s])-sum((M[s, j]*e(X[j]) for j in range(s)), 0*e(X[s])), i(X[s])-sum((M[s, j]*i(X[j]) for j in range(s)), 0*i(X[s])))
    def avail(self, x, s, o, X, M):
        """functionals of order o available before added stage s, with the index of the added row (None: seed row number)"""
        L = [(('seed', a), f) for a, f in enumerate(self.known(o))]
        for i in range(s):
            oi = self.o[i] if i < self.ns else self.k+1
            if oi >= o: L.append((('add', i), self.fun(x, 0, 0, o+1, i, X, M)[0]))
        return L
    def system(self, x):
        """(matrix, rhs) of condition (S2) for every added stage"""
        M, X, R = self.rows(x); out = []
        for s in range(self.ns+self.nt):
            o = self.o[s]-1 if s < self.ns else self.k; ka = x[self.ix[s][1]] if s < self.ns else x[self.ky+s-self.ns]
            F, D = self.fun(x, 0, 0, o+1, s, X, M); L = self.avail(x, s, o, X, M); out.append((L, D-ka*F, ka))
        return out, M, X, R
    def res(self, x):
        out = []
        for L, d, ka in self.system(x)[0]:
            B = np.array([f for _, f in L]).T.astype(float)          # monomials -> orthonormal polynomials on [0,1]
            T = self.T(B.shape[0]); B = T@B; d = T@d.astype(float); B = B/np.linalg.norm(B, axis=0)
            U, S, _ = np.linalg.svd(B, full_matrices=True); r = int((S > 1e-9*S[0]).sum()); out.append(d-U[:, :r]@(U[:, :r].T@d))
        return np.concatenate(out)
    _T = {}
    def T(self, m):
        if m not in self._T:
            from numpy.polynomial import legendre as L
            from math import comb
            self._T[m] = np.array([[(-1)**(n-j)*comb(n, j)*comb(n+j, j)*(2*n+1)**.5 if j <= n else 0. for j in range(m)] for n in range(m)])
        return self._T[m]
if __name__ == '__main__':
    import sys, time, json
    from scipy.optimize import least_squares
    from core import lobatto_inner
    cfg = sys.argv[1]; sd = int(sys.argv[2]); lim = float(sys.argv[3]); rng = np.random.default_rng(sd)
    if cfg == '19':     # order 19: K = 9, end block of 15 stages with means at Y0, Y1, Y2, Y8
        Y = lobatto_inner(9, (-.03852177085269735,)); free = [3, 4, 5, 6, 7]; steers = [7, 8, 8, 9, 9, 9]
    if cfg == '20':     # order 20: K = 10, end block of 18 stages with means at Y1, Y2, Y8, Y9
        from zseeds import Z33; Y = np.array(Z33[2:12]); free = [0, 3, 4, 5, 6, 7]; steers = [7, 8, 8, 8, 9, 9]
    T0 = time.time(); tr = 0; best = 1e9; hist = []
    while time.time()-T0 < lim:
        tr += 1; nodes = [1-Y[i] for i in free]; a = rng.choice(nodes); rest = [v for v in nodes if v != a]; rng.shuffle(rest)
        Pf = Prefix(10, steers, 9, np.array(rest)/a); x = rng.normal(size=Pf.N)*.5
        for s in range(Pf.ns): x[Pf.ix[s][0]] = rng.uniform(-.2, 1.4)
        x[Pf.ky:] = rng.normal(size=Pf.nt)*.2
        try: r = least_squares(Pf.res, x, method='lm', max_nfev=200*len(x), xtol=1e-15, ftol=1e-15, gtol=1e-15)
        except Exception as e: continue
        f = np.linalg.norm(r.fun); hist.append(f)
        if f < 1e-10:
            mx = abs(r.x).max()
            print(tr, round(time.time()-T0), '%.0e' % f, 'a', round(a, 4), 'max', round(mx, 2), 'nodes', np.round([r.x[i[0]] for i in Pf.ix], 3), flush=True)
            if mx < best: best = mx; json.dump(dict(cfg=cfg, a=a, targets=list(rest), steers=steers, x=list(r.x)), open('tmp/prefix%s_%d.json' % (cfg, sd), 'w'))
    print('tries', tr, 'smallest', np.sort(hist)[:8])
