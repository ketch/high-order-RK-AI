"""S_ij = sum b t_i t_j = 0 for a fixed linear solution with 28 stages; unknowns: hidden parameters of the right half, h = (r2, r3, x6/c, x8/c, x10/c, th)."""
import sys, json, time, numpy as np
import core, tab28
from core import *
R7 = range(7)
class Lin:
    def __init__(s, d, sqrt):
        """d: line of the list of linear solutions; numbers in the current arithmetic"""
        s.case = d['case']; s.z = z = d['z']; s.F = tab28.left_fun(z, s.case); s.R0 = tab28.right_fun(z); s.oms, s.g14 = tab28.omegas(s.F, s.R0, sqrt); s.c = z[6]
    def terms(s, h, full=False):
        one = core.ONE; zero = 0*one; F = s.F; c = s.c; R = tab28.right_half(s.R0, s.oms, s.g14, [h[0], h[1], h[2]*c, h[3]*c, h[4]*c]); th = h[5]; nr = 14; rr = [r for r in R.ann if r[0] >= 6]; u = one/(1-th); col = lambda r: r[:3]+[r[3]-th*u*r[4], u*r[4]]+r[5:]
        M = core.solve([[r[2][k] for k in R7] for r in rr], [col(r[1]) for r in rr]); y = [1-q for q in R.c]; nodes = [zero]+[w for w, p, q in F['live']]; m = [[sum((M[l][i]*core.BE[l][k] for l in R7), zero) for k in range(8)] for i in range(nr)]; N = len(nodes)
        X = core.solve([[core.pw(x, 6)[k] for x in nodes] for k in range(N)], [[m[i][k+1]-y[i]*m[i][k] for i in range(nr)]+[one/(k+1)-sum((m[i][k] for i in range(nr)), zero)] for k in range(N)])
        rho = [[X[a][i]/(nodes[a]-y[i]) for a in range(N)] for i in range(nr)]; b1 = [X[a][nr]+sum((rho[i][a] for i in range(nr)), zero) for a in range(N)]; eta = [m[i][0]-sum(rho[i], zero) for i in range(nr)]
        t = [[zero]+[p for w, p, q in F['live']], [zero]+[q for w, p, q in F['live']]]; T = [[-sum((rho[i][a]*tt[a] for a in range(N)), zero) for i in range(nr)] for tt in t]
        te = [[b1[a]*t[p][a]*t[q][a] for a in range(N)]+[T[p][i]*T[q][i]/eta[i] for i in range(nr)] for p, q in ((0, 0), (0, 1), (1, 1))]; return (te, b1, eta, T, y) if full else te
fsq = lambda d: d**.5 if d >= 0 else None
def S(L, h): return np.array([sum(t) for t in L.terms(list(h))])
def sc(L, h): q = [sum(map(abs, t)) for t in L.terms(list(h))]; q[1] = (q[0]*q[2])**.5; return np.array(q)
def jac(f, h):
    M = np.empty((3, 6))
    for k in range(6): e = 1e-6*max(.1, abs(h[k])); a = h.copy(); a[k] += e; b = h.copy(); b[k] -= e; M[:, k] = (f(a)-f(b))/(2*e)
    return M
def sample(r, D):
    while 1:
        a, b = r.uniform(-.3, 1.5, 2)
        if min(abs(a), abs(b), abs(a-.5), abs(a-b), abs(1-a), abs(1-b)) > .03 and abs(6*a*b-4*(a+b)+3) > .05: break
    return np.array([a, b, *(r.uniform(-.5, 2, 3)), r.uniform(-3, 3)])
ERR = (ZeroDivisionError, np.linalg.LinAlgError, OverflowError)
def newton(L, h, it=60):
    """least-norm steps; the scale of the equations is fixed at the start; a step must reduce the residual"""
    q = sc(L, h); f = lambda h: S(L, h)/q; v = f(h); n = np.linalg.norm(v)
    for _ in range(it):
        w = np.maximum(.1, np.abs(h)); U, s, V = np.linalg.svd(jac(f, h)*w, full_matrices=False); d = -(V.T/np.maximum(s, 1e-10*s[0]))@(U.T@v)*w; a = min(1, .3/np.abs(d/w).max())
        while a > 1e-4:
            try: u = f(h+a*d); m = np.linalg.norm(u)
            except ERR: m = np.inf
            if m < n*(1-.1*a): break
            a /= 2
        else: break
        h, v, n = h+a*d, u, m
        if n < 1e-12: break
    return h, n, np.linalg.norm(d/w)
if __name__ == '__main__':
    np.seterr(all='ignore'); fn, k, seed, T = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]); d = json.loads(open(fn).readlines()[k]); d['z'] = [float(a) for a in d['u']]; L = Lin(d, fsq); r = np.random.default_rng(seed); t0 = time.time(); tot = runs = 0; stat = []
    while time.time()-t0 < T:
        B = []
        for _ in range(100):
            h = sample(r, 0); tot += 1
            try: q = sc(L, h); f = lambda h: S(L, h)/q; w = np.maximum(.1, np.abs(h)); st = np.linalg.lstsq(jac(f, h)*w, f(h), rcond=1e-12)[0]; B.append((np.linalg.norm(st), h))
            except ERR: pass
        B = [b for b in B if np.isfinite(b[0])]; B.sort(key=lambda b: b[0])
        for s, h in B[:5]:
            runs += 1
            try: h2, n, st = newton(L, h)
            except ERR: continue
            stat.append(n)
            if n < 1e-9 and st < 1e-3: te, b1, eta, TT, y = L.terms(list(h2), True); print('ZERO', k, seed, 'step0 %.1e res %.1e last step %.1e max weight %.2e time %.0f' % (s, n, st, max(map(abs, b1+eta)), time.time()-t0), h2.tolist(), flush=True)
    print('END', k, seed, 'samples', tot, 'runs', runs, 'smallest residuals', ['%.1e' % a for a in sorted(stat)[:6]])
