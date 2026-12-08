"""lin28.py OUT FILES...: distinct zeros from the output of s28.py, refined with 60 digits on the nine equations lin9; nodes 12', 13'; table of usable linear solutions."""
import sys, re, json, numpy as np, s28, core, tab29, tab28, mpref
from mpmath import mp, mpf
np.seterr(all='ignore'); Z = []
for f in sys.argv[2:]:
    for l in open(f):
        m = re.match(r"Z (\S+) res (\S+) gap (\S+) cDX (\[.*?\]) nodes (\[.*?\])", l)
        if not m: continue
        case = 0 if float(m[1]) > 0 else 1; v = json.loads(m[4]); n = json.loads(m[5])
        if not any(q[0] == case and np.allclose(q[1], v, atol=1e-4) and np.allclose(q[2], n, atol=1e-3) for q in Z): Z.append((case, v, n))
print(len(Z), 'distinct'); out = open(sys.argv[1], 'x')
for case, v, n in Z:
    core.set_one(1.0)
    try:
        v, (n, f, al, be) = s28.newton(np.array(v), np.array(n), s28.RHOS[case]); Pa, Pb, m1, m2, gam, mom = s28.pencil(*v); r = np.linalg.solve(np.array([n**(k+1) for k in range(5)]), np.array([[m1[k+1], m2[k+1]] for k in range(5)]))
        a3, a4 = np.linalg.solve(np.array([[r[3, j], r[4, j]] for j in (0, 1)]), -np.array([r[0, j]+al*r[2, j] for j in (0, 1)])); u = np.array([n[0], n[2], al, n[3], n[4], a4, *v]); G = lambda u: np.array(tab28.lin9(list(u), case)); M = np.empty((9, 9)); g0 = np.abs(G(u)).max()
        for i in range(9): h = 1e-6*max(1e-2, abs(u[i])); a = u.copy(); a[i] += h; b = u.copy(); b[i] -= h; M[:, i] = (G(a)-G(b))/(2*h)
        mp.dps = 60; core.set_one(mpf(1)); z, e = mpref.refine(lambda y: tab28.lin9(y, case), [float(a) for a in u], M, verbose=False)
        if e > mpf(10)**-45: print(case, np.round(v, 4), np.round(n, 4), 'double %.1e' % g0, 'no convergence', mp.nstr(e, 3)); continue
        if max(abs(float(a)-b)/max(abs(b), .01) for a, b in zip(z, u)) > 1e-2: print(case, np.round(v, 4), 'moved to', [mp.nstr(a, 4) for a in z]); continue
        F, R = tab28.left_fun(z, case), tab28.right_fun(z); q = tab28.omegas(F, R, lambda d: mp.sqrt(d) if d >= 0 else None); sv = np.linalg.svd(M/np.abs(M).max(1)[:, None])[1]
        om = None if q is None else [float(o[0]) for o in q[0]]; print(case, 'c D X', np.round(v, 4), 'nodes', np.round(n, 4), 'al be %.3g %.3g' % (al, be), "12', 13':", om if om is None else np.round(om, 4), 'sv %.0e' % sv[-1])
        if om: out.write(json.dumps(dict(case=case, u=[mp.nstr(a, 50) for a in z], om=om))+'\n')
    except (ZeroDivisionError, np.linalg.LinAlgError, TypeError) as ex: print(case, v, type(ex).__name__)
