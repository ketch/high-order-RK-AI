# Contains material from D. K. Zhang's RKResearch (Apache License 2.0), modified here; see THIRD_PARTY.md.
"""End blocks in multiple precision (mpmath): linear seed, extension, data for the assembly.  Formulas as in zseeds.py and extend.py
(re-implemented from D. K. Zhang's files)."""
import numpy as np, mpmath as mp
from mpla import solve, null, lstsq, zeros
M = mp.mpf
def E(x, m): x = M(x); return np.array([x**j for j in range(m)], dtype=object)
def I(x, m, q=0): x = M(x); return np.array([x**(j+q+1)/(j+q+1) for j in range(m)], dtype=object)
def jac(K): return [M((-1)**(K-k)*int(mp.binomial(K+1, k+1))*int(mp.binomial(K+2+k, k))) for k in range(K+1)]
def grid(K, coef):
    """zeros of J_K + coef[0] J_{K-1} + ..., increasing"""
    p = jac(K)
    for i, a in enumerate(coef):
        for k, v in enumerate(jac(K-1-i)): p[k] += a*v
    r0 = np.sort(np.roots([float(v) for v in p[::-1]]).real); f = lambda x: mp.polyval(p[::-1], x); df = [k*p[k] for k in range(1, K+1)]; out = []
    for r in r0:
        x = M(float(r))
        for _ in range(12): x = x-f(x)/mp.polyval(df[::-1], x)
        assert abs(f(x)) < M(10)**(-mp.mp.dps+12)*abs(p[K]); out.append(x)
    return np.array(out, dtype=object)
def qw(x): n = len(x); return solve(np.array([E(v, n) for v in x]).T, I(1, n))
prod = lambda it: mp.fprod(list(it))
def word8(x, complete=True):
    x = np.array([M(v) for v in x], dtype=object); y = 1-x; w = qw(x); n = 8
    u = np.array([1/(w[i]*prod(x[i]-x[j] for j in range(n) if j != i)) for i in range(n)], dtype=object)
    rho = w*u*u*x*y; mo = [rho@x**k for k in range(4)]; q0, q1 = solve([[mo[0], mo[1]], [mo[1], mo[2]]], [-mo[2], -mo[3]])
    root = (-q1+mp.sqrt(q1*q1-4*q0))/2; R = -q1-root; h = u*x*(x-root); k = u*y*(x-R); h = h*(x[1]**3/(6*h[1])); k = k*(y[6]**3/(6*k[6]))
    B = zeros(8, 8)
    for i in range(1, 5):
        m = min(i+1, 3); f = [x[i], x[i]**2/2, x[i]**3/3+h[i]][:m]; B[i, :m] = w[i]*solve(np.array([E(v, m) for v in x[:m]]).T, f)
    for j in range(8):
        st = max(5, j); m = 8-st; z = y[j]; f = [z, z**2/2, z**3/3+k[j]][:m]
        B[st:, j] = solve(np.array([E(v, m) for v in y[st:]]).T, [w[j]*f[l]-sum((B[i, j]*y[i]**l for i in range(5)), M(0)) for l in range(m)])
    def dd(z, ix):
        v = zeros(8)
        for i in ix: v[i] = 1/prod(z[i]-z[j] for j in ix if j != i)
        return v
    U3, U4, V0, V1 = dd(y, [3, 4, 5, 6]), dd(y, [4, 5, 6, 7]), dd(x, [0, 1, 2, 3]), dd(x, [1, 2, 3, 4]); X3, Y3 = x**3, y**3; a, b = U4@k, V0@h; c0 = M(1)/1120
    Dg = a*b*c0-(a*Y3-k)@B@(b*X3-h)
    if not complete: return Dg
    dirs = [(U3, V0), (U4, V0), (U4, V1)]; fs = [(Y3, X3, c0), (k, X3, 0), (Y3, h, 0)]
    for cc, (p, q) in zip(solve([[(v@p)*(q@z) for p, q in dirs] for v, z, t in fs], [t-v@B@z for v, z, t in fs]), dirs):
        for i in range(8):
            for j in range(i+1): B[i, j] += cc*p[i]*q[j]
    return Dg, np.array([B[i]/w[i] for i in range(8)]), w
def add_targets(A, c, hiF, hiR, i0, targets, m):
    n = len(c); e = np.array([[M(int(i == j)) for j in range(n)] for i in range(n)], dtype=object)
    for q, y in enumerate(targets):
        i = i0+q; old = [s for s in range(i) if c[s] == y]; l = len(old)+1; mean = sum([e[s] for s in old], e[i])/l
        co, err = lstsq(np.array(hiF+[E(y, m)]).T, I(y, m)); assert err < M(10)**(-mp.mp.dps//3), ('target', q, mp.nstr(err, 5))
        A[i] = l*(co[:-1]@np.array(hiR)+co[-1]*mean)-sum([A[s] for s in old], zeros(n)); c[i] = y; assert abs(A[i].sum()-y) < M(10)**(-mp.mp.dps//3)
        hiF.append(E(y, m)); hiR.append(mean)
def core8(A8, w8, z, h, steers, targets, branch):
    n = 15; A = zeros(n, n); A[:8, :8] = A8; A[8, :8] = 2*w8-A8[7]; c = zeros(n); c[:8] = z; c[8] = M(1); Z = zeros(n-8)
    e = np.array([[M(int(i == j)) for j in range(n)] for i in range(n)], dtype=object); end = (e[7]+e[8])/2; mu = [np.concatenate([w8*z**q, Z]) for q in range(4)]
    bf = lambda m, q: [E(0, m), E(1, m)]+[I(1, m, i) for i in range(q)]; br = lambda q: [e[0], end]+mu[:q]
    co = solve(np.array(bf(6, 3)+[E(h, 6)]).T, I(h, 6)); A[9] = co@np.array(br(3)+[e[9]]); c[9] = h
    Cf = lambda s, m: sum(w8[i]/(z[i]-s)*E(z[i], m) for i in range(8)); Kf = lambda s, m: sum(w8[i]/(z[i]-s)*I(z[i], m) for i in range(8))
    hiF, hiR = bf(8, 1), br(1); lowF, lowR = bf(7, 2)+[E(h, 7)], br(2)+[e[9]]
    for q, s in enumerate(steers):
        lk = null(lowF); hk = null(hiF+[f for y in targets[:2-q] for f in (E(y, 8), I(y, 8))]); assert len(lk) == 2-q and len(hk) == 1+q
        Mx = np.array([hk@E(h, 8), hk@Cf(s, 8)]).T; v = hk@E(s, 8); P = [lk@I(s, 7), lk@I(h, 7), lk@Kf(s, 7)]; Q = [lk@E(s, 7), lk@E(h, 7), lk@Cf(s, 7)]
        if q == 0:
            a0, a1 = v[0]/Mx[0, 0], -Mx[0, 1]/Mx[0, 0]; d0, d1 = P[0]-a0*P[1], -a1*P[1]-P[2]; f0, f1 = Q[0]-a0*Q[1], -a1*Q[1]-Q[2]
            det = lambda u, t: u[0]*t[1]-u[1]*t[0]; aa, bb, cc = det(d1, f1), det(d0, f1)+det(d1, f0), det(d0, f0); D = bb*bb-4*aa*cc; assert D > 0, 'complex'
            b = (-bb+branch*mp.sqrt(D))/(2*aa); a = a0+a1*b
        else: a, b = solve(Mx, v)
        D, F = P[0]-a*P[1]-b*P[2], Q[0]-a*Q[1]-b*Q[2]; g = (D@F)/(F@F); i = 10+q; T = a*e[9]+np.concatenate([b*w8/(z-s), Z])
        df = lambda m: I(s, m)-a*I(h, m)-b*Kf(s, m); ff = lambda m: E(s, m)-a*E(h, m)-b*Cf(s, m)
        co, err = lstsq(np.array(lowF).T, df(7)-g*ff(7)); assert err < M(10)**(-mp.mp.dps//3), err
        A[i] = co@np.array(lowR)+T@A-g*T; A[i, i] = g; c[i] = s; r = e[i]-T; hiF.append(ff(8)); hiR.append(r); lowF.append(ff(7)); lowR.append(r)
    add_targets(A, c, hiF, hiR, 12, targets, 8)
    return A, c, np.array(hiF), np.array(hiR)
def core_order19(branch):
    """K = 9; returns dict(A, c, Pi, Y, means) in the variable y on [0,1]"""
    K = 9; gg = [4, 3, 2, 7, 1, 6]
    def seednodes(l): Y = grid(K, (l,)); return Y, np.array([M(0), *[Y[i]/Y[8] for i in gg], M(1)], dtype=object)
    l = mp.findroot(lambda l: word8(seednodes(l)[1], False)*10**9, (M('-.03852177085'), M('-.038521770855')), tol=M(10)**(-2*mp.mp.dps+30), verify=False)
    Y, z = seednodes(l); Dg, A8, w8 = word8(z); assert abs(Dg) < M(10)**(-mp.mp.dps+25), mp.nstr(Dg, 5)
    d = Y[8]; V = Y/d; V[8] = M(1); A, c, hF, hR = core8(A8, w8, z, V[3], [V[0], 1/d], [V[0], V[1], V[2]], branch)
    Pi = solve(hF, hR); Pi = np.array([Pi[j]/d**j for j in range(8)]); lab = [0]+[g+1 for g in gg]+[9, 9, 4, 1, 10, 1, 2, 3]; nodes = np.array([M(0), *Y, M(1)], dtype=object)
    assert max(abs(c[i]*d-nodes[lab[i]]) for i in range(15)) < M(10)**(-mp.mp.dps+10)
    return dict(A=A*d, Pi=Pi, lab=lab, nodes=nodes, means=[9, 1, 2, 3], lam=l)
