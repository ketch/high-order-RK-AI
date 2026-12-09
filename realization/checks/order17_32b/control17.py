"""control17.py  [N]: zeros with f != 0 of the generators of exact17.py when the last equations of (REC) are removed (Y1: one, Y0 and Y2: two): as many equations as unknowns.
Newton from random complex starts, then refined with 60 digits.  Printed: residual of the equations that are kept, |f|, |fc|, size of the removed equations at the zero (must not be 0: the full system is empty)."""
import sys, random, numpy as np, mpmath as mp, exact17 as E
mp.mp.dps = 60
def setup(X, D, drop):
    _, names, full = E.system(X, D, 'e'); _, _, kept = E.system(X, D, 'e', drop=drop); fix = {'n1': 1, 'w1': 1, 'w2': 1, 'w3': 1}; var = [v for v in names if v not in fix and v != 'b' and not (v == 'c' and X != 'Y1')]
    def ev(gens, x, one):
        val = dict(zip(var, x)); val.update({k: one for k in fix}); val.setdefault('c', one*0)
        if 'b' in names: val['b'] = val['f']*val['c']
        out = []
        for q in gens:
            z = one*0
            for m, a in q.items():
                w = one*a
                for n, e in zip(names, m):
                    for _ in range(e): w = w*val[n]
                z = z+w
            out.append(z)
        return out
    kept = [q for q in kept if not ('b' in names and set(q) == {t for t in q} and len(q) == 2 and all(abs(a) == 1 for a in q.values()) and any(m[names.index('c')] and m[names.index('f')] for m in q))]      # fc = b is built in
    return var, kept, full, ev
for X, D, drop in (('Y1', 7, 1), ('Y1', 6, 1), ('Y1', 5, 1), ('Y2', 7, 2), ('Y2', 6, 2), ('Y0', 7, 2), ('Y0', 6, 2)):
    var, kept, full, ev = setup(X, D, drop); sc = [max(abs(a) for a in q.values()) for q in kept]; rng = np.random.default_rng(5); n = len(var); good = []
    if len(kept) != n: print(X, D, 'drop', drop, ': equations', len(kept), 'unknowns', n, '(not square, skipped)'); continue
    F = lambda x: np.array(ev(kept, list(x), 1.0+0j))/sc
    for start in range(4000):
        x = rng.normal(size=n)*3**rng.normal(size=n)+1j*rng.normal(size=n)*rng.integers(0, 2)
        try:
            for it in range(60):
                y = F(x); h = 1e-7; Jm = np.array([(F(x+h*(1+abs(x[j]))*np.eye(n)[j])-y)/(h*(1+abs(x[j]))) for j in range(n)]).T; d = np.linalg.solve(Jm, y); x = x-d*min(1, 2/(1e-9+np.max(abs(d)/(1+abs(x)))))
                if not np.all(np.isfinite(x)) or np.max(abs(x)) > 1e8: raise ValueError
                if np.max(abs(d)/(1+abs(x))) < 1e-9: break
            else: continue
        except (ValueError, np.linalg.LinAlgError, FloatingPointError): continue
        if abs(x[var.index('f')]) < 1e-4: continue
        good.append(x)
        if len(good) == 2: break
    for x in good:
        z = mp.matrix([mp.mpc(a) for a in x]); G = lambda z: mp.matrix([a/s for a, s in zip(ev(kept, list(z), mp.mpc(1)), sc)])
        for it in range(8):
            y = G(z); h = mp.mpf(10)**-30; Jm = mp.matrix(n, n)
            for j in range(n):
                zz = z.copy(); zz[j] += h; q = (G(zz)-y)/h
                for i in range(n): Jm[i, j] = q[i]
            z = z-mp.lu_solve(Jm, y)
        res = max(abs(a) for a in G(z)); f = z[var.index('f')]; c = z[var.index('c')] if 'c' in var else None; miss = max(abs(a)/max(abs(b) for b in q.values()) for a, q in zip(ev(full, list(z), mp.mpc(1)), full))
        print(X, 'D =', D, 'without the last', drop, 'of (REC):', n, 'unknowns; zero with residual', mp.nstr(res, 2), ' f =', mp.nstr(f, 6), '' if c is None else ' c = '+mp.nstr(c, 6), ' r_D =', mp.nstr(z[var.index('r%d' % D)], 5), ' largest residual of the full system:', mp.nstr(miss, 3), flush=True)
    if not good: print(X, D, drop, 'no zero found from 4000 starts')
