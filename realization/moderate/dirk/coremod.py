"""Exact versions modulo a prime of zseeds.word8 and extend.core8, and the tangent space of the variety of cores."""
import numpy as np, sys
from fp import F
class M:
    def __init__(s, p): s.p = p; s.f = F(p); s.iv = s.f.inv
    def E(s, x, m): return np.array([pow(int(x), j, s.p) for j in range(m)], dtype=np.int64)
    def I(s, x, m, q=0): return np.array([pow(int(x), j+q+1, s.p)*s.iv(j+q+1) % s.p for j in range(m)], dtype=np.int64)
    def prod(s, it):
        r = 1
        for a in it: r = r*(int(a) % s.p) % s.p
        return r
    def qw(s, x):
        n = len(x); return s.f.solve(np.array([s.E(v, n) for v in x]).T, [s.iv(j+1) for j in range(n)])
    def word8(s, x):
        """None if a square root is missing or the weights vanish; otherwise (defect, A, w)"""
        p, iv = s.p, s.iv; x = np.array(x, dtype=np.int64) % p; y = (1-x) % p; w = s.qw(x); n = 8
        if w is None or (w == 0).any(): return None
        dot = lambda a, b: int((np.asarray(a)*np.asarray(b) % p).sum() % p)
        u = np.array([iv(w[i]*s.prod(x[i]-x[j] for j in range(n) if j != i)) for i in range(n)])
        rho = w*u % p*u % p*x % p*y % p; X = [s.E(v, 5) for v in x]; mo = [dot(rho, [X[i][k] for i in range(n)]) for k in range(4)]
        q = s.f.solve([[mo[0], mo[1]], [mo[1], mo[2]]], [-mo[2], -mo[3]])
        if q is None: return None
        q0, q1 = map(int, q); sq = s.f.sqrt(q1*q1-4*q0)
        if sq is None: return None
        root = (sq-q1)*iv(2) % p; R = (-q1-root) % p
        h = u*x % p*((x-root) % p) % p; k = u*y % p*((x-R) % p) % p
        if h[1] == 0 or k[6] == 0: return None
        cu = lambda a: s.prod([a, a, a])
        h = h*(cu(x[1])*iv(6*h[1]) % p) % p; k = k*(cu(y[6])*iv(6*k[6]) % p) % p
        B = np.zeros((8, 8), dtype=np.int64); i2, i3 = iv(2), iv(3)
        for i in range(1, 5):
            m = min(i+1, 3); t = int(x[i]); fv = [t, t*t*i2, cu(t)*i3+int(h[i])][:m]
            so = s.f.solve(np.array([s.E(v, m) for v in x[:m]]).T, fv)
            if so is None: return None
            B[i, :m] = w[i]*so % p
        Yp = np.array([s.E(v, 5) for v in y])
        for j in range(8):
            st = max(5, j); m = 8-st; z = int(y[j]); fv = [z, z*z*i2 % p, (cu(z)*i3+int(k[j])) % p][:m]
            rhs = [int(w[j])*fv[l]-dot(B[:5, j], Yp[:5, l]) for l in range(m)]
            so = s.f.solve(Yp[st:, :m].T, rhs)
            if so is None: return None
            B[st:, j] = so
        def dd(z, ix):
            v = np.zeros(8, dtype=np.int64)
            for i in ix: v[i] = iv(s.prod(z[i]-z[j] for j in ix if j != i))
            return v
        U3, U4, V0, V1 = dd(y, [3, 4, 5, 6]), dd(y, [4, 5, 6, 7]), dd(x, [0, 1, 2, 3]), dd(x, [1, 2, 3, 4])
        X3 = np.array([cu(a) for a in x]); Y3 = np.array([cu(a) for a in y]); a, b = dot(U4, k), dot(V0, h); c0 = iv(1120)
        bil = lambda l, r: dot(l, s.f.mul(B, np.asarray(r).reshape(-1, 1))[:, 0])
        D = (a*b*c0-bil((a*Y3-k) % p, (b*X3-h) % p)) % p
        dirs = [(U3, V0), (U4, V0), (U4, V1)]; fs = [(Y3, X3, c0), (k, X3, 0), (Y3, h, 0)]
        if D: return D, None, None
        so = s.f.solve([[dot(v, P)*dot(Q, z) for P, Q in dirs] for v, z, t in fs], [t-bil(v, z) for v, z, t in fs])
        if so is None: return None
        for cc, (P, Q) in zip(so, dirs): B = (B+int(cc)*np.tril(np.outer(P, Q) % p)) % p
        return 0, np.array([[B[i, j]*iv(w[i]) % p for j in range(8)] for i in range(8)]), w
    def core8(s, A8, w8, z, h, steers, targets):
        p, iv, f = s.p, s.iv, s.f; E, I = s.E, s.I; n = 15
        pad = lambda v: np.concatenate([v, np.zeros(n-len(v), dtype=np.int64)])
        A = np.zeros((n, n), dtype=np.int64); A[:8, :8] = A8; A[8, :8] = (2*w8-A8[7]) % p; c = np.zeros(n, dtype=np.int64); c[:8] = z; c[8] = 1
        e = np.eye(n, dtype=np.int64); end = (e[7]+e[8])*iv(2) % p
        mu = [pad(w8*np.array([pow(int(t), q, p) for t in z]) % p) for q in range(4)]
        bf = lambda m, q: [E(0, m), E(1, m)]+[I(1, m, i) for i in range(q)]; br = lambda q: [e[0], end]+mu[:q]
        lin = lambda co, R: f.mul(np.array(co).reshape(1, -1), np.array(R))[0]
        co = f.solve(np.array(bf(6, 3)+[E(h, 6)]).T, I(h, 6))
        if co is None: return None
        A[9] = lin(co, br(3)+[e[9]]); c[9] = h
        cw = lambda t: np.array([w8[i]*iv(z[i]-t) % p for i in range(8)])
        Cf = lambda t, m: lin(cw(t), [E(v, m) for v in z]); Kf = lambda t, m: lin(cw(t), [I(v, m) for v in z])
        hiF, hiR = bf(8, 1), br(1); lowF, lowR = bf(7, 2)+[E(h, 7)], br(2)+[e[9]]
        at = lambda K, v: f.mul(K, np.asarray(v).reshape(-1, 1))[:, 0]
        for q, t in enumerate(steers):
            t = int(t) % p; lk = f.null(lowF); tg = targets[:2-q]; hk = f.null(hiF+[g for y in tg for g in (E(y, 8), I(y, 8))])
            if len(lk) != 2-q or len(hk) != 1+q: return None
            a_, b_, v = at(hk, E(h, 8)), at(hk, Cf(t, 8)), at(hk, E(t, 8))
            P = [at(lk, I(t, 7)), at(lk, I(h, 7)), at(lk, Kf(t, 7))]; Q = [at(lk, E(t, 7)), at(lk, E(h, 7)), at(lk, Cf(t, 7))]
            if q == 0:
                if a_[0] == 0: return None
                ia = iv(a_[0]); a0, a1 = int(v[0])*ia % p, -int(b_[0])*ia % p
                d0, d1, f0, f1 = [(u % p) for u in (P[0]-a0*P[1], -a1*P[1]-P[2], Q[0]-a0*Q[1], -a1*Q[1]-Q[2])]
                det = lambda u, t: (int(u[0])*int(t[1])-int(u[1])*int(t[0])) % p
                aa, bb, cc = det(d1, f1), (det(d0, f1)+det(d1, f0)) % p, det(d0, f0); sq = f.sqrt(bb*bb-4*aa*cc)
                if sq is None or aa == 0: return None
                b = (sq-bb)*iv(2*aa) % p; a = (a0+a1*b) % p
            else:
                so = f.solve(np.array([a_, b_]).T, v)
                if so is None: return None
                a, b = map(int, so)
            D, Fq = (P[0]-a*P[1]-b*P[2]) % p, (Q[0]-a*Q[1]-b*Q[2]) % p; nz = np.nonzero(Fq)[0]
            if len(nz) == 0: return None
            g = int(D[nz[0]])*iv(Fq[nz[0]]) % p; i = 10+q; T = (a*e[9]+pad(b*cw(t) % p)) % p
            df = lambda m: (I(t, m)-a*I(h, m)-b*Kf(t, m)) % p; ff = lambda m: (E(t, m)-a*E(h, m)-b*Cf(t, m)) % p
            co = f.solve(np.array(lowF).T, df(7)-g*ff(7)); assert co is not None
            A[i] = (lin(co, lowR)+lin(T, A)-g*T) % p; assert A[i, i:].max() == 0; A[i, i] = g; c[i] = t; assert A[i].sum() % p == t
            r = (e[i]-T) % p; hiF.append(ff(8)); hiR.append(r); lowF.append(ff(7)); lowR.append(r)
        for q, y in enumerate(targets):
            y = int(y) % p; i = 12+q; old = [j for j in range(i) if c[j] == y]; m = len(old)+1
            mean = (e[i]+sum([e[j] for j in old], 0*e[0]))*iv(m) % p
            co = f.solve(np.array(hiF+[E(y, 8)]).T, I(y, 8)); 
            if co is None: return None
            A[i] = (m*lin(co, hiR+[mean])-sum([A[j] for j in old], 0*e[0])) % p; c[i] = y
            hiF.append(E(y, 8)); hiR.append(mean)
        return A, c, np.array(hiF), np.array(hiR)
def check_front(m, A, c, k):
    """dimension data of the system: for j <= k the rank of E_j, and of F_j (pure columns)"""
    p, f = m.p, m.f; n = len(c); X = np.ones((1, n), dtype=np.int64); pure = np.zeros((0, n), dtype=np.int64); out = []; tot = np.zeros((0, n), dtype=np.int64)
    for j in range(k+1):
        cj = np.array([pow(int(v), j, p) for v in c]); D = (X-cj) % p
        pure = f.rref(np.concatenate([pure, D]))[0]; tot = f.rref(np.concatenate([tot, cj[None]]+[pure]))[0]; out.append((len(tot), len(pure)))
        X = np.concatenate([(j+1)*f.mul(X, A.T) % p, X*c % p])
        if j >= 2: X = np.unique(X, axis=0)
    return out
