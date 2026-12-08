"""First block with front 9 and five marks (22 stages with the 11-stage seed of order 10), by elimination.

Normalized variable: seed interval [0,1].  U = polynomials of degree <= 9 on which all rows of order 9 (E0, E1, int, three steers) vanish, dim U = 4.
The targets y1..y4 exist if and only if U meets the spaces Phi_j = { (q prod_{i<j}(t-y_i)^2 t^2(1-t)^2)' , deg <= 9 }, j = 1..4, of dimensions 7, 5, 3, 1,
in dimension >= 5-j (j = 1: no condition).  With f4 = generator of Phi_4 this means for the steers nu3, nu4, nu5 of order 9
  nu3(f4) = 0;  nu4 in span(nu3) on Phi_3;  nu5 in span(nu3, nu4) on Phi_2.
Multiples of nu3 (nu3, nu4) can be added to nu4 (nu5): gauge.  Given x0, x1, x2 and two coefficients of the third steer, each condition is ONE scalar equation, for
x3, x4 and x5 in turn.  Everything else: linear systems and one real root of a cubic (kappa of the fourth steer).
The same code runs in floating point and in mpmath (object arrays)."""
import numpy as np, mpmath as mp, sys, time, json
import mpla
class Bad(Exception): pass
O = [7, 8, 8, 9, 9, 9]; GOOD = [[], [0], [0, 1], [1, 2], [1, 2, 3], [1, 2, 3, 4]]
class Flag:
    def __init__(self, y, hp=False, P=10):
        self.hp = hp; self.P = P; self.y = y; self.num = mp.mpf if hp else float; one = self.num(1); z = one*0
        if not hp:
            from prefix import Prefix
            self.T = {m: Prefix.T(Prefix.__new__(Prefix), m) for m in range(1, 12)}; self.Ti = {m: np.linalg.inv(T) for m, T in self.T.items()}
        self.W = {o: self.null(self.known(o)) for o in (6, 7, 8, 9)}
        def phi(roots, m):                       # derivatives of t^j base, degree <= 9
            b = [one]
            for r in roots: b = [(b[i-1] if i else z)-(r*b[i] if i < len(b) else z) for i in range(len(b)+1)]
            out = []
            for j in range(m): F = [z]*j+b; out.append([F[i]*i for i in range(1, len(F))]+[z]*(11-len(F)))
            A = np.array(out, dtype=object if hp else float)
            if hp: return A
            A = A@self.Ti[10]; return np.linalg.qr(A.T)[0].T if len(A) > 1 else A/np.linalg.norm(A)
        db = [z, z, one, one]
        self.f4 = phi(db+[y[0]]*2+[y[1]]*2+[y[2]]*2, 1); self.P3 = phi(db+[y[0]]*2+[y[1]]*2, 3); self.P2 = phi(db+[y[0]]*2, 5)
    def E(self, x, m): v = np.array([x**j for j in range(m)]); return v if self.hp else self.T[m]@v
    def I(self, x, m, q=0): v = np.array([x**(j+q+1)/(j+q+1) for j in range(m)]); return v if self.hp else self.T[m]@v
    def known(self, o): one = self.num(1); return [self.E(one*0, o+1), self.E(one, o+1)]+[self.I(one, o+1, q) for q in range(self.P-o)]
    def null(self, rows):
        if self.hp: return mpla.null(rows)
        B = np.array(rows)
        if not np.isfinite(B).all(): raise Bad
        B = B/np.linalg.norm(B, axis=1, keepdims=True); U, S, Vt = np.linalg.svd(B)
        if S[-1] < 1e-10: raise Bad
        return Vt[len(B):]
    def solve(self, A, b):
        if self.hp: return mpla.solve(A, b)
        try: return np.linalg.solve(np.array(A), np.array(b))
        except np.linalg.LinAlgError: raise Bad
    def ev(self, row, op, m): return sum(row[j]*op(self.X[j], m) for j in range(len(self.X)) if row[j] != 0)
    def cols(self, s, x):                        # rho_i = R_i (C-x)^(-1), so that R_s = delta_s - sum beta_i rho_i
        return [np.array([self.R[i][j]/(self.X[j]-x) if j < s else self.R[i][j]*0 for j in range(6)]) for i in GOOD[s]]
    def unit(self, s): return np.array([self.num(int(j == s)) for j in range(6)])
    def quad(self, d0, d1, f0, f1, br):
        det = lambda u, t: u[0]*t[1]-u[1]*t[0]; a, b, c = det(d1, f1), det(d0, f1)+det(d1, f0), det(d0, f0); D = b*b-4*a*c
        if not D > 0: raise Bad
        return (-b+br*(mp.sqrt(D) if self.hp else D**.5))/(2*a)
    def kap(self, K, row, m):
        D, F = K@self.ev(row, self.I, m), K@self.ev(row, self.E, m); k = (D@F)/(F@F); e = max(abs(v) for v in D-k*F); s = max(abs(v) for v in D); return k, e/s
    def put(self, s, x, be, ka): row = self.unit(s)-sum((b*c for b, c in zip(be, self.cols(s, x))), self.unit(s)*0); self.R.append(row); self.be.append(list(be)); self.ka.append(ka); return row
    def first(self, p):
        """steers of orders 7, 8, 8 from p = (x0, x1, x2, b0, b1)"""
        x0, x1, x2, b0, b1 = p; self.X, self.R, self.be, self.ka, self.err = [], [], [], [], []; E, I = self.E, self.I
        K = self.W[6]; self.X.append(x0); r = self.unit(0); k, e = self.kap(K, r, 7); self.put(0, x0, [], k); L7 = self.known(7)+[E(x0, 8)]
        K = self.null(L7); c = self.cols(1, x1)[0]; self.X.append(x1); ev = self.ev; u = self.unit(1); Du, Dc, Fu = K@ev(u, I, 8), K@ev(c, I, 8), K@ev(u, E, 8); b = (Du[0]*Fu[1]-Du[1]*Fu[0])/(Dc[0]*Fu[1]-Dc[1]*Fu[0]); r = u-b*c; k, e = self.kap(K, r, 8); self.err.append(e); self.put(1, x1, [b], k)
        K = self.null(L7+[ev(r, E, 8)]); c = self.cols(2, x2); self.X.append(x2); r = self.unit(2)-b0*c[0]-b1*c[1]; k, e = self.kap(K, r, 8); self.put(2, x2, [b0, b1], k)
        self.V8 = self.null(self.known(8)+[ev(self.R[i], E, 9) for i in (1, 2)])
    def third(self, x3, sel):
        """roots (value of nu3(f4), coefficients, kappa); sel = None: all real roots, otherwise kappa near sel"""
        del self.X[3:], self.R[3:], self.be[3:], self.ka[3:]; c = self.cols(3, x3); self.X.append(x3); u = self.unit(3); ev, E, I, K = self.ev, self.E, self.I, self.V8
        F = [K@ev(v, E, 9) for v in (u, *c)]; D = [K@ev(v, I, 9) for v in (u, *c)]; out = []      # (D-kappa F) (1,-b1,-b2) = 0
        if self.hp:
            det = lambda k: mp.det(mp.matrix([[D[j][i]-k*F[j][i] for j in range(3)] for i in range(3)])); ks = [mp.findroot(det, (sel, sel*(1+mp.mpf(10)**-9)), tol=mp.mpf(10)**(-2*mp.mp.dps+20), verify=False)]
        else:
            import scipy.linalg as sl
            try: w = sl.eig(np.array(D).T, np.array(F).T, right=False)
            except (ValueError, np.linalg.LinAlgError): raise Bad
            ks = sorted(v.real for v in w if np.isfinite(v) and abs(v.imag) < 1e-9*max(1e-3, abs(v)))
            if sel is not None and ks: ks = [min(ks, key=lambda k: abs(k-sel))]
        for k in ks:
            M = np.array([D[j]-k*F[j] for j in range(3)]).T
            if self.hp: v = min((mpla.null(M[[i, j]])[0] for i, j in ((0, 1), (0, 2), (1, 2))), key=lambda v: max(abs(t) for t in M@v)/max(abs(t) for t in v))
            else: v = np.linalg.svd(M)[2][2]
            be = [-v[1]/v[0], -v[2]/v[0]]; r = u-be[0]*c[0]-be[1]*c[1]; fr = ev(r, E, 10); out.append(((self.f4@fr)[0]/(1+sum(abs(b) for b in be)), be, k))
        return out
    def set3(self, x3, sel):
        (g, be, k), = self.third(x3, sel); self.err = self.err[:1]+[abs(g)]; self.put(3, x3, be, k); self.n3 = self.ev(self.R[3], self.E, 10)
        self.L8 = self.known(8)+[self.ev(self.R[i], self.E, 9) for i in (1, 2, 3)]; self.K4 = self.null(self.L8)
    def fourth(self, x4, b3=0):
        """nu4 - mu nu3 = 0 on Phi_3 with the gauge b3; returns (det, coefficients, row); (S2) holds if det = 0"""
        del self.X[4:], self.R[4:], self.be[4:], self.ka[4:]; c = self.cols(4, x4); self.X.append(x4); u = self.unit(4); ev, E, I = self.ev, self.E, self.I
        A = np.array([self.P3@ev(c[0], E, 10), self.P3@ev(c[1], E, 10), self.P3@self.n3]).T; rh = self.P3@(ev(u, E, 10)-b3*ev(c[2], E, 10)); co = self.solve(A, rh); be = [co[0], co[1], self.num(1)*b3]
        r = u-sum(b*t for b, t in zip(be, c)); D, F = self.K4@ev(r, I, 9), self.K4@ev(r, E, 9); z = 1+sum(abs(b) for b in be); return (D[0]*F[1]-D[1]*F[0])/z**2, be, r
    def set4(self, x4, b3=0):
        g, be, r = self.fourth(x4, b3); k, e = self.kap(self.K4, r, 9); self.err = self.err[:2]+[e]; self.put(4, x4, be, k); self.n4 = self.ev(r, self.E, 10); self.K5 = self.null(self.L8+[self.ev(r, self.E, 9)])
    def fifth(self, x5, b3=0, b4=0):
        """nu5 in span(nu3, nu4) on Phi_2, 5 equations, 4 unknowns (gauge b3, b4); returns (defect, coefficients, row)"""
        del self.X[5:], self.R[5:], self.be[5:], self.ka[5:]; c = self.cols(5, x5); self.X.append(x5); u = self.unit(5); ev, E = self.ev, self.E
        A = np.array([self.P2@v for v in (ev(c[0], E, 10), ev(c[1], E, 10), self.n3, self.n4)]).T; rh = self.P2@(ev(u, E, 10)-b3*ev(c[2], E, 10)-b4*ev(c[3], E, 10))
        if not self.hp and not np.isfinite(A).all(): raise Bad
        if self.hp: l = mpla.null(A.T)[0]
        else: l = np.linalg.svd(A.T)[2][4]; l = l*np.sign(np.linalg.det(np.column_stack([A, l])))     # continuous sign
        co, er = mpla.lstsq(A, rh) if self.hp else (np.linalg.lstsq(A, rh, rcond=None)[0], 0); be = [co[0], co[1], self.num(1)*b3, self.num(1)*b4]
        return (l@rh), be, u-sum(b*t for b, t in zip(be, c))
    def finish(self, x5, b3=0, b4=0):
        g, be, r = self.fifth(x5, b3, b4); self.err = self.err[:3]+[abs(g)]; k, e = self.kap(self.K5, r, 9); self.put(5, x5, be, k); E, I, ev = self.E, self.I, self.ev
        rows = self.known(9)+[ev(self.R[i], E, 10) for i in (3, 4, 5)]; self.ky = []
        for y in self.y:
            K = self.null(rows); e, d = K@E(y, 10), K@I(y, 10); ka = (e@d)/(e@e); self.ky.append(ka); self.err.append(max(abs(v) for v in d-ka*e)/max(abs(v) for v in d)); rows.append(E(y, 10))
        x = []
        for s in range(6): x += [self.X[s], self.ka[s], *self.be[s]]
        return np.array(x+self.ky)
def roots(f, xs, avoid, tol=1e-9):
    """sign changes of the branches of f (list of values) on the points xs, refined by bisection; returns [(x, branch)]"""
    out = []; prev = None
    for x in xs:
        try: cur = f(x)
        except Bad: prev = None; continue
        if prev is not None and len(prev) == len(cur):
            for i, (u, v) in enumerate(zip(prev, cur)):
                if not u*v < 0: continue
                lo, hi = xp, x; w = 9
                for _ in range(48):
                    mid = (lo+hi)/2
                    try: w = f(mid)
                    except Bad: w = 9; break
                    if len(w) <= i: w = 9; break
                    w = w[i]
                    if w*u > 0: lo = mid
                    else: hi = mid
                if abs(w) < tol and min(abs(mid-a) for a in avoid) > 3e-3: out.append((mid, i))
        prev, xp = cur, x
    return out
def search(nodes, rng, lim, cfg, out, size=None, npts=40):
    T = time.time(); best = 1e99; cnt = dict(tries=0, r3=0, r4=0, r5=0, ok=0); pts = lambda: np.sort(rng.uniform(-.3, 1.7, npts))
    while time.time()-T < lim:
        cnt['tries'] += 1; a = rng.choice(nodes); rest = [v for v in nodes if v != a]; rng.shuffle(rest); y = np.array(rest[:4])/a; fl = Flag(list(y)); p = [*rng.uniform(-.2, 1.4, 3), *rng.normal(size=2)*rng.choice([.1, .5, 2])]
        try: fl.first(p)
        except Bad: continue
        for x3, i in roots(lambda x: [v[0] for v in fl.third(x, None)], pts(), [0, 1, *fl.X[:3]]):
            cnt['r3'] += 1; k3 = fl.third(x3, None)[i][2]
            try: fl.set3(x3, k3)
            except Bad: continue
            for x4, _ in roots(lambda x: [fl.fourth(x)[0]], pts(), [0, 1, *fl.X[:4]]):
                cnt['r4'] += 1
                try: fl.set4(x4)
                except Bad: continue
                for x5, _ in roots(lambda x: [fl.fifth(x)[0]], pts(), [0, 1, *fl.X[:5]]):
                    cnt['r5'] += 1
                    try: x = fl.finish(x5)
                    except Bad: continue
                    if max(fl.err) > 1e-5: continue
                    cnt['ok'] += 1; val = blocksize(x, y, a) if size else abs(x).max()
                    if val < best:
                        best = val; print(cnt, round(time.time()-T), 'size %.4g' % val, 'err %.0e' % max(fl.err), 'a %.4f' % a, 'y', np.round(y*a, 3), 'X', np.round(fl.X, 3), flush=True)
                        json.dump(dict(cfg=cfg, a=a, targets=list(rest[:4]), single=list(rest[4:]), steers=O, p=[float(t) for t in p], k3=float(k3), x3=x3, x4=x4, x5=x5, x=list(x)), open(out, 'w'))
                    fl.set4(x4)
                fl.set3(x3, k3)
    print(cnt, 'best', best)
_seed = []
def blocksize(x, y, a):
    """largest |a_ij| of the first block on [0,a] (floating point), including the rows Pi"""
    from prefix import Prefix
    if not _seed: from seed10 import load; A, b = load(); _seed.extend([A.astype(float), b.astype(float)])
    As, bs = _seed; s0 = 11; pf = Prefix(10, O, 9, np.array(y)); sysm, Mr, X, R = pf.system(x); n = s0+1+len(X); A = np.zeros((n, n)); A[:s0, :s0] = As; A[s0, :s0] = bs; cs = As.sum(1); e = np.eye(n)
    def rowof(t): return [e[0], e[s0]][t[1]] if t[0] == 'seed' and t[1] < 2 else np.concatenate([bs*cs**(t[1]-2), np.zeros(n-s0)]) if t[0] == 'seed' else np.concatenate([np.zeros(s0+1), R[t[1]]]) if t[1] < 6 else e[s0+1+t[1]]
    for s, (L, d, ka) in enumerate(sysm):
        B = np.array([f for _, f in L]).T; T = pf.T(B.shape[0]); B = T@B; nb = np.linalg.norm(B, axis=0); co = np.linalg.lstsq(B/nb, T@d, rcond=None)[0]/nb; m = np.concatenate([np.zeros(s0+1), Mr[s]]); i = s0+1+s
        A[i] = sum(c*rowof(t) for c, (t, _) in zip(co, L))+m@A-ka*m; A[i, i] += ka
    L = pf.avail(x, len(X), 9, X, Mr); T = pf.T(10); F = np.array([f for _, f in L])@T.T; Pi = np.linalg.solve(F, np.array([rowof(t) for t, _ in L])); g = [T@pf.I(u/a, 10) for u in (.2, .4, .6, .8, 1.)]      # integrals over [0,u] in the physical variable
    return a*max(np.abs(A).max(), max(np.abs(v@Pi).max() for v in g))
if __name__ == '__main__':
    from prefred import marks
    cfg = sys.argv[1]; sd = int(sys.argv[2]); search(marks(cfg), np.random.default_rng(sd), float(sys.argv[3]), cfg, 'flag%s_%d.json' % (cfg, sd), size=1)
