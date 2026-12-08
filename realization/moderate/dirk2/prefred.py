"""Reduced form of prefix.py: the conditions (S2) of the steers are solved exactly (small eigenvalue problems for kappa and
some coefficients); only the conditions for the targets are left for Levenberg-Marquardt."""
import numpy as np, sys, time, json, scipy.linalg as sl
from prefix import Prefix
class Bad(Exception): pass
class Red:
    def __init__(self, P, steers, k, targets, branch):
        self.pf = Prefix(P, steers, k, targets); self.branch = branch; self.dims = []; pf = self.pf; self.ref = None      # ref: kappas of a nearby solution, to follow a branch
        for s, o in enumerate(steers):
            j = o-1; av = 2+P-j+sum(1 for i in range(s) if steers[i] >= j); u = max(j+1-av, 0); g = len(pf.good[s])+1
            assert g >= u, (s, g, u); self.dims.append((u, g-max(u, 1)))       # unknowns solved: kappa and u-1 coefficients
        self.nf = [1+f for _, f in self.dims]; self.N = sum(self.nf)
    def ker(self, rows, m):
        T = self.pf.T(m); B = np.array(rows)@T.T
        if not np.isfinite(B).all() or not np.abs(B).sum(1).all(): raise Bad
        B = B/np.linalg.norm(B, axis=1, keepdims=True); U, S, Vt = np.linalg.svd(B)
        if S[-1] < 1e-9*S[0]: raise Bad
        return Vt[len(B):]@T
    def expand(self, q):
        pf = self.pf; x = np.zeros(pf.N); n = pf.ns; X = np.zeros(n); R = np.eye(n); o = 0; Fs = []
        E, I = pf.E, pf.I
        def ev(row, op, m): return sum((row[j]*op(X[j], m) for j in range(n) if row[j] != 0), np.zeros(m))
        for s in range(n):
            u, fr = self.dims[s]; X[s] = q[o]; fb = q[o+1:o+1+fr]; o += 1+fr; m = pf.o[s]; good = pf.good[s]
            K = self.ker(pf.known(m-1)+[ev(R[i], E, m) for i in range(s) if pf.o[i] >= m-1], m); assert len(K) == u, (len(K), u)
            cols = []
            for i in good:
                row = np.zeros(n)
                for j in range(s): row[j] = -R[i, j]/(X[j]-X[s])
                cols.append(row)
            ns = max(u, 1)-1; solved, free = good[:ns], good[ns:]
            base = np.zeros(n); base[s] = 1
            for b, row in zip(fb, cols[ns:]): base = base+b*row
            Fm = np.array([K@ev(v, E, m) for v in [base]+cols[:ns]]).T; Dm = np.array([K@ev(v, I, m) for v in [base]+cols[:ns]]).T
            if u:
                if not (np.isfinite(Fm).all() and np.isfinite(Dm).all()): raise Bad
                nF = np.linalg.norm(Fm, axis=0); nD = np.linalg.norm(Dm, axis=0); sc = 1/np.maximum(nF, nD)     # some columns of Fm vanish: infinite eigenvalues
                (al, bt), V = sl.eig(Dm*sc, Fm*sc, homogeneous_eigvals=True); V = V*sc[:, None]
                fin = [i for i in range(u) if abs(bt[i]) > 1e-9*abs(al[i]) and abs((al[i]/bt[i]).imag) < 1e-10*max(1, abs(al[i]/bt[i])) and abs(V[0, i]) > 1e-9*np.abs(V[:, i]).max()]
                if not fin: raise Bad
                fin.sort(key=lambda i: (al[i]/bt[i]).real); i = fin[self.branch[s] % len(fin)] if self.ref is None else min(fin, key=lambda i: abs(np.arctan((al[i]/bt[i]).real*5)-np.arctan(self.ref[s]*5))); ka = (al[i]/bt[i]).real; v = (V[:, i]/V[0, i]).real
                be = v[1:]/v[0]
            else: be = np.zeros(0); ka = .1           # no condition (S2): kappa is free and does not enter the functional
            row = base+sum((b*c for b, c in zip(be, cols[:ns])), np.zeros(n)); R[s] = row
            a = pf.ix[s]; x[a[0]] = X[s]; x[a[1]] = ka; x[a[2]:a[3]] = np.concatenate([be, fb])
        self.R, self.X = R, X
        return x
    def res(self, q, full=False):
        pf = self.pf; k = pf.k; E, I = pf.E, pf.I
        try: x = self.expand(q)
        except Bad: return None
        try: return self._tail(x, k, E, I, pf)
        except Bad: return None
    def _tail(self, x, k, E, I, pf):
        rows = pf.known(k)+[sum(self.R[i, j]*E(self.X[j], k+1) for j in range(pf.ns)) for i in range(pf.ns) if pf.o[i] >= k]; out = []
        for t, y in enumerate(pf.y):
            K = self.ker(rows, k+1); e, d = K@E(y, k+1), K@I(y, k+1); ka = (e@d)/(e@e); x[pf.ky+t] = ka; r = (d-ka*e)/np.linalg.norm(e); out.append(r); rows.append(E(y, k+1))
        self.x = x; return np.concatenate(out)
def solve(R, q, it=150):
    r = R.res(q)
    if r is None: return q, 9
    F = r@r; lam = 1e-2
    for t in range(it):
        J = []
        for i in range(R.N):
            h = 1e-7*max(1, abs(q[i])); e = np.zeros(R.N); e[i] = h; a, b = R.res(q+e), R.res(q-e)
            if a is None or b is None: return q, 9
            J.append((a-b)/(2*h))
        J = np.array(J).T; H = J.T@J; g = J.T@r; ok = False
        for _ in range(12):
            dq = -np.linalg.solve(H+lam*np.diag(np.diag(H)+1e-9), g); rn = R.res(q+dq)
            if rn is not None and rn@rn < F: ok = True; break
            lam *= 5
        if not ok: break
        stall = rn@rn > .98*F; q = q+dq; r = rn; F = r@r; lam = max(lam/8, 1e-14)
        if F < 1e-26 or (stall and t > 60): break
    return q, F**.5
CFG = {'19': ([7, 8, 8, 9, 9, 9], 9), '20': ([7, 8, 8, 9, 9, 9], 9)}   # 20: four double targets, the sixth mark is a single target added later
def marks(cfg):
    from core import lobatto_inner; from zseeds import Z33
    if cfg == '19': Y = lobatto_inner(9, (-.03852177085269735,)); return [1-Y[i] for i in (3, 4, 5, 6, 7)]
    if cfg[:2] == '20': return [1-Z33[2+i] for i in (0, 3, 4, 5, 6, 7)]
if __name__ == '__main__':
    cfg = sys.argv[1]; sd = int(sys.argv[2]); lim = float(sys.argv[3]); rng = np.random.default_rng(sd); steers, k = CFG[cfg]
    T = time.time(); tr = ok = 0; best = 1e99; hist = []; nodes = marks(cfg)
    while time.time()-T < lim:
        tr += 1; a = rng.choice(nodes); rest = [v for v in nodes if v != a]; rng.shuffle(rest); single = rest[4:]; rest = rest[:4]
        R = Red(10, steers, k, np.array(rest)/a, rng.integers(0, 6, len(steers))); q = []
        for n in R.nf: q += [rng.uniform(-.3, 1.5)]+list(rng.normal(size=n-1)*.5)
        q, F = solve(R, np.array(q)); hist.append(F)
        if F < 1e-11:
            R.res(q); f2 = np.linalg.norm(R.pf.res(R.x)); ok += 1; mx = abs(R.x).max()
            if mx < best:
                best = mx; json.dump(dict(cfg=cfg, a=a, targets=list(rest), single=list(single), steers=steers, x=list(R.x)), open('prefix%s_%d.json' % (cfg, sd), 'w'))
                print(tr, round(time.time()-T), '%.0e' % F, 'check in prefix.py %.0e' % f2, 'a %.4f' % a, 'max %.1f' % mx, 'steer nodes', np.round(R.X, 3), flush=True)
    print('tries', tr, 'ok', ok, 'smallest', np.sort(hist)[:8], flush=True)
