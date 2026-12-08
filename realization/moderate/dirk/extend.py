# Contains material from D. K. Zhang's RKResearch (Apache License 2.0), modified here; see THIRD_PARTY.md.
"""Extension of a seed (linear order P on [0,1], s stages, nodes z, weights w, last node 1) to a system with front k.
Follows the 'steer' construction in Zhang's file (see zseeds.py), re-implemented.
Functionals on polynomials are vectors of values on t^0..t^(m-1)."""
import numpy as np
from scipy.linalg import null_space
E = lambda x, m: np.array([x**j for j in range(m)], float)
I = lambda x, m, q=0: np.array([x**(j+q+1)/(j+q+1) for j in range(m)])
def ker(rows, m):
    M = np.array([r[:m] for r in rows]); U, S, Vt = np.linalg.svd(M); rk = int((S > 1e-11*S[0]).sum()); assert rk == len(M), ('rank', S)
    return Vt[rk:]
def comb(rows_f, rows_r, f, tol=1e-7):
    """row realizing the functional f as a combination of known functionals"""
    M = np.array(rows_f).T; co, *_ = np.linalg.lstsq(M, f, rcond=1e-13)
    err = np.abs(M@co-f).max(); assert err < tol, ('not representable', err)
    return co@np.array(rows_r)
def core8(A8, w8, z, h, steers, targets, branch=-1):
    n = 15; A = np.zeros((n, n)); A[:8, :8] = A8; A[8, :8] = 2*w8-A8[7]; c = np.zeros(n); c[:8] = z; c[8] = 1
    e = np.eye(n); end = (e[7]+e[8])/2; mu = [np.concatenate([w8*z**q, np.zeros(n-8)]) for q in range(4)]
    bf = lambda m, q: [E(0, m), E(1, m)]+[I(1, m, i) for i in range(q)]; br = lambda q: [e[0], end]+mu[:q]
    co = np.linalg.solve(np.array(bf(6, 3)+[E(h, 6)]).T, I(h, 6)); A[9] = co@np.array(br(3)+[e[9]]); c[9] = h
    Cf = lambda s, m: sum(w8[i]/(z[i]-s)*E(z[i], m) for i in range(8)); Kf = lambda s, m: sum(w8[i]/(z[i]-s)*I(z[i], m) for i in range(8))
    hiF, hiR = bf(8, 1), br(1); lowF, lowR = bf(7, 2)+[E(h, 7)], br(2)+[e[9]]
    for q, s in enumerate(steers):
        lk = ker(lowF, 7); tg = targets[:2-q]; hk = ker(hiF+[f for y in tg for f in (E(y, 8), I(y, 8))], 8)
        M = np.array([hk@E(h, 8), hk@Cf(s, 8)]).T; v = hk@E(s, 8)   # a*E_h + b*C_s = E_s on hk
        P = [lk@I(s, 7), lk@I(h, 7), lk@Kf(s, 7)]; Q = [lk@E(s, 7), lk@E(h, 7), lk@Cf(s, 7)]
        if q == 0:
            a0, a1 = v[0]/M[0, 0], -M[0, 1]/M[0, 0]
            d0, d1 = P[0]-a0*P[1], -a1*P[1]-P[2]; f0, f1 = Q[0]-a0*Q[1], -a1*Q[1]-Q[2]
            det = lambda u, t: u[0]*t[1]-u[1]*t[0]
            rt = np.roots([det(d1, f1), det(d0, f1)+det(d1, f0), det(d0, f0)]); assert abs(rt[0].imag) < 1e-12, ('complex', rt)
            rt = np.sort(rt.real); b = rt[0 if branch < 0 else 1]; a = a0+a1*b
        else: a, b = np.linalg.solve(M, v)
        D, F = P[0]-a*P[1]-b*P[2], Q[0]-a*Q[1]-b*Q[2]; g = (D@F)/(F@F)
        i = 10+q; T = a*e[9]+np.concatenate([b*w8/(z-s), np.zeros(n-8)])
        df = lambda m: I(s, m)-a*I(h, m)-b*Kf(s, m); ff = lambda m: E(s, m)-a*E(h, m)-b*Cf(s, m)
        G = comb(lowF, lowR, df(7)-g*ff(7)); A[i] = G+T@A-g*T; A[i, i] = g; c[i] = s; assert abs(A[i].sum()-s) < 1e-7, A[i].sum()-s
        r = e[i]-T; hiF.append(ff(8)); hiR.append(r); lowF.append(ff(7)); lowR.append(r)
    for q, y in enumerate(targets):
        i = 12+q; old = [s for s in range(i) if abs(c[s]-y) < 1e-12]; m = len(old)+1
        mean = (e[i]+sum([e[s] for s in old], np.zeros(n)))/m
        # mean row M with M A = I_y = combination of hi functionals and E_y (realized by M itself)
        co, *_ = np.linalg.lstsq(np.array(hiF+[E(y, 8)]).T, I(y, 8), rcond=1e-13); err = np.abs(np.array(hiF+[E(y, 8)]).T@co-I(y, 8)).max(); assert err < 1e-7, err
        A[i] = m*(co[:-1]@np.array(hiR)+co[-1]*mean)-sum([A[s] for s in old], np.zeros(n)); c[i] = y
        hiF.append(E(y, 8)); hiR.append(mean)
    return A, c, hiF, hiR
