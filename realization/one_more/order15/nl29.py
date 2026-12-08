"""Nonlinear equations S_ij = sum b t_i t_j = 0 together with the seven join equations: least-norm Gauss-Newton in 20 unknowns (double precision).
v = (left 8, right 6, r2, r3, h6, h9, h11, th).  Uses the functionals and the right half only (no left tableau)."""
import sys, time, numpy as np
import core, tab29, lin29
from core import *
W7 = range(7)
def full(v):
    """join equations, normalized S, and data"""
    v = list(v); F = core.left_fun(v[:8]); R0 = core.right_fun(v[8:14]); E = core.joineq(F, R0); R = tab29.right_half(R0, F, v[14:19]); th = v[19]; one = core.ONE
    rr = [r for r in R.ann if r[0] >= 6]; u = one/(1-th); col = lambda r: r[:3]+[r[3]-th*u*r[4], u*r[4]]+r[5:]; rows = [col(r[1]) for r in rr]; nr = 14
    Mi = core.solve([[r[2][k] for k in W7] for r in rr], rows)                # f_i coefficients: Mi[k][i]
    y = [1-h for h in R.c]; nodes = [0*one]+[w for w, p, q in F['live']]; m = [[sum((Mi[l][i]*core.BE[l][k] for l in W7), 0*one) for k in range(8)] for i in range(nr)]
    V = [[core.pw(x, 6)[k] for x in nodes] for k in W7]; X = core.solve(V, [[m[i][k+1]-y[i]*m[i][k] for i in range(nr)]+[one/(k+1)-sum((m[i][k] for i in range(nr)), 0*one)] for k in W7])
    rho = [[X[a][i]/(nodes[a]-y[i]) for a in W7] for i in range(nr)]; b1 = [X[a][nr]+sum((rho[i][a] for i in range(nr)), 0*one) for a in W7]; eta = [m[i][0]-sum(rho[i], 0*one) for i in range(nr)]
    t = [[0*one]+[p for w, p, q in F['live']], [0*one]+[q for w, p, q in F['live']]]; T = [[-sum((rho[i][a]*tt[a] for a in W7), 0*one) for i in range(nr)] for tt in t]
    terms = [[b1[a]*t[p][a]*t[q][a] for a in W7]+[T[p][i]*T[q][i]/eta[i] for i in range(nr)] for p, q in ((0, 0), (0, 1), (1, 1))]
    return E, terms, dict(nodes=nodes, y=y, b1=b1, eta=eta, t=t, T=T)
SC = [np.ones(3)]
def scale(v): te = full(v)[1]; s = [sum(map(abs, x)) for x in te]; s[1] = (s[0]*s[2])**.5; return np.array(s)
def G(v): E, te, d = full(v); return np.array([e/q for e, q in zip(E, lin29.S)]+[sum(x)/q for x, q in zip(te, SC[0])])       # SC is fixed during a run
def run(v, it=80, verbose=0):
    f = G(v); n = np.linalg.norm(f); n0 = n
    for k in range(it):
        M = lin29.jac(G, v, f); U, s, Vt = np.linalg.svd(M*np.maximum(.05, np.abs(v)), full_matrices=False); d = -(Vt.T/np.maximum(s, 1e-9*s[0]))@(U.T@f)*np.maximum(.05, np.abs(v)); a = min(1, .3/np.abs(d/np.maximum(.2, np.abs(v))).max()); ok = 0
        while a > 1e-3:
            y = v+a*d
            try: g = G(y); m = np.linalg.norm(g)
            except ZeroDivisionError: m = np.inf
            if m < n*(1-.1*a): ok = 1; break
            a /= 2
        if verbose: print('   ', k, '%.2e' % n, '%.1e' % a, np.round(f[7:], 3), flush=True)
        if not ok: break
        v, f, n = y, g, m
        if n < 1e-11: break
    return v, n
def hid(r, C):
    while 1:
        a, b = r.uniform(.05, 1.2, 2)
        if abs(a-.5) > .05 and abs(a-b) > .05 and abs(6*a*b-4*(a+b)+3) > .1 and abs(1-a) > .05 and abs(1-b) > .05: break
    return [a, b, C*r.uniform(-.3, 1.6), C*r.uniform(-.3, 1.6), r.uniform(0, 1), r.uniform(-2, 2)]
def starts(z, r, N, keep):
    """random hidden parameters, ranked by the length of the least-norm step for S = 0 in the hidden parameters"""
    out = []
    for _ in range(N):
        h = np.array(hid(r, z[8])); v = np.concatenate([z, h])
        try:
            SC[0] = scale(v); g = lambda h: G(np.concatenate([z, h]))[7:]; f = g(h); M = lin29.jac(g, h, f); w = np.maximum(.1, np.abs(h)); d = np.linalg.lstsq(M*w, f, rcond=1e-10)[0]; out.append((np.linalg.norm(d), v, SC[0]))
        except (ZeroDivisionError, np.linalg.LinAlgError): pass
    out.sort(key=lambda q: q[0]); return out[:keep]
if __name__ == '__main__':
    seed = int(sys.argv[1]); r = np.random.default_rng(seed); t0 = time.time(); nl = 0; tr = 0; np.seterr(all='ignore')
    while time.time()-t0 < float(sys.argv[2]):
        try: z, n = lin29.run(lin29.sample(r)); tr += 1
        except (ZeroDivisionError, np.linalg.LinAlgError): continue
        if n > 1e-9: continue
        nl += 1; print('LIN', seed, tr, nl, '%.0f' % (time.time()-t0), z.tolist(), flush=True)
        for q, v, sc in starts(z, r, 150, 5):
            SC[0] = sc
            try: w, n = run(v)
            except (ZeroDivisionError, np.linalg.LinAlgError): continue
            m = 0
            if n < 1e-8: d = full(w)[2]; m = max(map(abs, d['b1']+d['eta']))
            print('NL' if n < 1e-8 else 'nl', seed, nl, 'step %.2e start %.1e end %.2e max b %.1e time %.0f' % (q, np.linalg.norm(G(v)[7:]), n, m, time.time()-t0), w.tolist() if n < 1e-8 else '', flush=True)
