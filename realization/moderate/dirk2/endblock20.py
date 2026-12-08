# Contains material from D. K. Zhang's RKResearch (Apache License 2.0), modified here; see THIRD_PARTY.md.
"""End block with front 8 and 18 stages (order 20) in multiple precision.  Seed: D. K. Zhang's 10-stage linear method of order 9 (33 equations
`total33` in his replay file, re-implemented); extension: helper at y = 1, steers at Y3, Y5, Y0, targets Y2, Y1, Y8 (his choice)."""
import numpy as np, mpmath as mp, sys
from mpla import solve, null, lstsq, zeros
from endblock import E, I, jac, qw, add_targets, prod
from zseeds import Z33
M = mp.mpf; scope = [1, 2, 4, 6, 7, 8]; perm = [0, 3, 5, 4, 2, 1]; cells = [(i, j) for i in range(6) for j in range(i+1)]
pv = lambda p, t: mp.polyval(p[::-1], t)
def nodal_mean(Z):
    p = [M(1)]
    for x in Z: p = [(p[i-1] if i else 0)-(x*p[i] if i < len(p) else 0) for i in range(len(p)+1)]
    return sum(c/(i+1) for i, c in enumerate(p))
def total33(u):
    la, mu = u[:2]; Y = u[2:12]; G = [Y[i]/Y[9] for i in scope]; Z = [M(0), *G, M(1)]; X = [G[i] for i in perm]; y = [1-v for v in X]; w = qw(Z); W = [w[i+1] for i in perm]
    a, b = G[4], 1-G[2]; H = lambda x: x*(x-a); K = lambda x: x*(x-b); IH = lambda x: x*x*(x/3-a/2); IK = lambda x: x*x*(x/3-b/2)
    eta = lambda t, g: -(t**4/4-g*t**3)/(t*t/2-g*t); he = eta(X[5], IH(X[5])/H(X[5])); ke = eta(y[0], IK(y[0])/K(y[0]))
    hc = lambda t: t**3+he*t; kc = lambda t: t**3+ke*t; ih = lambda t: t**4/4+he*t*t/2; ik = lambda t: t**4/4+ke*t*t/2
    B = zeros(6, 6)
    for q, (i, j) in enumerate(cells): B[i, j] = u[12+q]
    P = [jac(8), jac(9), jac(10)]; r = [pv(P[2], t)+la*pv(P[1], t)+mu*pv(P[0], t) for t in Y]+[nodal_mean(Z)]
    for i in range(1, 5):
        for j in range(1, 5):
            if i+j < 8: r.append(sum(B[k, l]*X[k]**i*y[l]**j for k, l in cells)-M(int(mp.factorial(i)*mp.factorial(j)))/int(mp.factorial(i+j+2)))
    for i, K0, I0 in [(0, K, IK), (1, K, IK), (1, kc, ik)]: r.append(sum(B[i, j]*K0(y[j]) for j in range(6))-W[i]*I0(y[i]))
    for j, H0, I0 in [(5, H, IH), (4, H, IH), (4, hc, ih)]: r.append(sum(B[i, j]*H0(X[i]) for i in range(6))-W[j]*I0(X[j]))
    vl = [sum(B[i, j]*y[j] for j in range(6))-W[i]*y[i]**2/2 for i in range(6)]; ul = [sum(B[i, j]*X[i] for i in range(6))-W[j]*X[j]**2/2 for j in range(6)]
    r.append(sum(a_*b_/c for a_, b_, c in zip(ul, vl, W))); return np.array(r, dtype=object)
def refine33(verbose=True):
    u = np.array([M(float(v)) for v in Z33], dtype=object); h = M(10)**(-mp.mp.dps//2)
    for t in range(12):
        r = total33(u); J = zeros(33, 33)
        for i in range(33): v = u.copy(); v[i] += h; J[:, i] = (total33(v)-r)/h
        d = solve(J, -r); u = u+d; e = max(abs(v) for v in d)
        if verbose: print('  seed newton', t, mp.nstr(max(abs(v) for v in r), 3), mp.nstr(e, 3))
        if e < M(10)**(-mp.mp.dps*3//4): break
    assert e < M(10)**(-mp.mp.dps//2); return u
def word9(v):
    """10 stages, linear order 9; same formulas as zseeds.word9"""
    Y = v[2:12]; sub = np.array([M(0), *[Y[i]/Y[9] for i in scope], M(1)], dtype=object); w = qw(sub); x = np.array([sub[i+1] for i in perm]); y = 1-x
    W = np.array([w[i+1] for i in perm]); a, b = sub[5], 1-sub[3]; B = zeros(6, 6)
    for q, (i, j) in enumerate(cells): B[i, j] = v[12+q]
    S = np.array([B[i]/W[i] for i in range(6)]); idx = perm.index(2); ww = np.array([w[7], W[idx]/2, *[W[j]/2 if j == idx else W[j] for j in range(6)]])
    gp = lambda u, t, a: u[0]+t*(u[1]-u[0])/a; gj = lambda u, t, a: t*(u[0]+t*(u[1]-u[0])/(2*a)); e8 = [[M(int(i == j)) for j in range(8)] for i in range(8)]
    L = zeros(8, 8); L[1, 0] = L[1, 1] = b/2
    for i in range(6):
        for j in range(8):
            u = e8[j]; site = np.array([(u[n+2]+u[1])/2 if n == idx else u[n+2] for n in range(6)], dtype=object)
            t = gj(u, y[i], b)+S[i]@(site-np.array([gp(u, yy, b) for yy in y], dtype=object)); L[i+2, j] = 2*t-L[1, j] if i == idx else t
    yy = np.array([M(0), b, *y], dtype=object); XX = 1-yy[::-1]; T = np.array([[ww[7-j]*L[7-j, 7-i]/ww[7-i] for j in range(8)] for i in range(8)], dtype=object); A = zeros(10, 10); A[1, 0] = A[1, 1] = a/2
    A[2:, 2:] = T
    for i in range(8):
        for j in range(2):
            u = [M(int(j == 0)), M(int(j == 1))]; A[i+2, j] = gj(u, XX[i], a)-T[i]@np.array([gp(u, t, a) for t in XX], dtype=object)
    up = max(abs(A[i, j]) for i in range(10) for j in range(i+1, 10)); assert up < M(10)**(-mp.mp.dps//2), mp.nstr(up, 5)
    return np.array([[A[i, j] if j <= i else M(0) for j in range(10)] for i in range(10)], dtype=object), np.array([w[0], M(0), *ww[::-1]], dtype=object), Y, A.sum(1)
def quad(d0, d1, f0, f1, br):
    """t with det(d0+t d1, f0+t f1) = 0"""
    det = lambda u, t: u[0]*t[1]-u[1]*t[0]; a, b, c = det(d1, f1), det(d0, f1)+det(d1, f0), det(d0, f0); D = b*b-4*a*c
    if D <= 0: raise ValueError('complex')
    return (-b+br*mp.sqrt(D))/(2*a)
def core9(A0, w, z, h, steers, targets, br, small=None):
    n = 18; s0 = 10; tol = M(10)**(-mp.mp.dps//3); A = zeros(n, n); A[:s0, :s0] = A0; A[s0, :s0] = 2*w-A0[9]; c = zeros(n); c[:s0] = z; c[s0] = M(1); Z = zeros(n-s0)
    e = np.array([[M(int(i == j)) for j in range(n)] for i in range(n)], dtype=object); end = (e[9]+e[10])/2; mu = [np.concatenate([w*z**q, Z]) for q in range(4)]
    bf = lambda m, q: [E(0, m), E(1, m)]+[I(1, m, i) for i in range(q)]; br_ = lambda q: [e[0], end]+mu[:q]; sup = [i for i in range(s0) if w[i] != 0]
    Cf = lambda s, m: sum(w[i]/(z[i]-s)*E(z[i], m) for i in sup); Kf = lambda s, m: sum(w[i]/(z[i]-s)*I(z[i], m) for i in sup); Cr = lambda s: np.array([w[i]/(z[i]-s) if i in sup else M(0) for i in range(s0)]+list(Z), dtype=object)
    def put(i, s, T, ff, df, lowF, lowR, m, g):
        co, err = lstsq(np.array(lowF).T, df(m)-g*ff(m)); assert err < tol, ('S2', i, mp.nstr(err, 5)); A[i] = co@np.array(lowR)+T@A-g*T; A[i, i] += g; c[i] = s; assert abs(A[i].sum()-s) < tol, i; return e[i]-T
    # helper: order 7, on P_6 the known rows are E0, E1 and three moments
    k = null(bf(7, 3)); assert len(k) == 2; bh = quad(k@I(h, 7), -(k@Kf(h, 7)), k@E(h, 7), -(k@Cf(h, 7)), br[0]); hf = lambda m: E(h, m)-bh*Cf(h, m); hd = lambda m: I(h, m)-bh*Kf(h, m)
    g = (k@hd(7))@(k@hf(7))/((k@hf(7))@(k@hf(7))); hr = put(11, h, bh*Cr(h), hf, hd, bf(7, 3), br_(3), 7, g)
    lowF, lowR = bf(8, 2)+[hf(8)], br_(2)+[hr]; hiF, hiR = bf(9, 1), br_(1)
    for q, s in enumerate(steers):
        if q == 0:                              # explicit: I_s - a hd - b Kf in span(lowF)
            k2 = null(bf(8, 2)); co = solve(np.array([k2@hd(8), k2@Kf(s, 8), k2@hf(8), k2@E(s, 8)]).T, k2@I(s, 8)); assert abs(co[3]) < tol, ('explicit steer', mp.nstr(co[3], 5)); a, b, g = co[0], co[1], M(0)
        elif q == 1:
            hk = null(hiF+[f for y in targets[:2] for f in (E(y, 9), I(y, 9))]); lk = null(lowF); assert len(hk) == 1 and len(lk) == 2; u, v, t = hk@E(s, 9), hk@hf(9), hk@Cf(s, 9); a0, a1 = u[0]/v[0], -t[0]/v[0]
            b = quad(lk@(I(s, 8)-a0*hd(8)), lk@(-a1*hd(8)-Kf(s, 8)), lk@(E(s, 8)-a0*hf(8)), lk@(-a1*hf(8)-Cf(s, 8)), br[1]); a = a0+a1*b
        else:
            hk = null(hiF+[E(targets[0], 9), I(targets[0], 9)]); lk = null(lowF); assert len(hk) == 2 and len(lk) == 1; a, b = solve(np.array([hk@hf(9), hk@Cf(s, 9)]).T, hk@E(s, 9))
        ff = lambda m: E(s, m)-a*hf(m)-b*Cf(s, m); df = lambda m: I(s, m)-a*hd(m)-b*Kf(s, m)
        if q: D, F = lk@df(8), lk@ff(8); g = (D@F)/(F@F)
        r = put(12+q, s, a*hr+b*Cr(s), ff, df, lowF, lowR, 8, g); hiF.append(ff(9)); hiR.append(r); lowF.append(ff(8)); lowR.append(r)
    add_targets(A, c, hiF, hiR, 15, targets, 9)
    return A, c, np.array(hiF), np.array(hiR)
def core_order20(br, u=None):
    u = refine33() if u is None else u; A0, w, Y, z = word9(u); d = Y[9]; V = Y/d; V[9] = M(1); gr = [M(0), *V]; z0 = z; z = np.array([min(gr, key=lambda v: abs(v-t)) for t in z0], dtype=object); assert max(abs(v) for v in z-z0) < M(10)**(-mp.mp.dps//2)      # nodes equal to the grid values exactly (add_targets compares them)
    A, c, hF, hR = core9(A0, w, z, 1/d, [V[3], V[5], V[0]], [V[2], V[1], V[8]], br)
    Pi = solve(hF, hR); Pi = np.array([Pi[j]/d**j for j in range(9)]); nodes = np.array([M(0), *Y, M(1)], dtype=object); lab = []
    for i in range(18): l = min(range(12), key=lambda l: abs(nodes[l]-c[i]*d)); assert abs(nodes[l]-c[i]*d) < M(10)**(-mp.mp.dps//2), i; lab.append(l)
    return dict(A=A*d, Pi=Pi, lab=lab, nodes=nodes, means=[10, 2, 3, 9], u=u)
def linear_rows(C, k):
    """Pi reproduces polynomials: Pi w(A,C)1 = coefficients of w^ for all words of length <= k"""
    A, Pi = C['A'], C['Pi']; c = A.sum(1); n = len(c); V = [(np.array([M(1)]*n), [M(1)])]; worst = M(0)
    for j in range(k+1):
        for v, p in V:
            r = Pi@v; r[:len(p)] = r[:len(p)]-np.array(p, dtype=object); worst = max(worst, max(abs(t) for t in r))
        V = [x for v, p in V for x in ((c*v, [M(0)]+p), (A@v, [M(0)]+[t/(i+1) for i, t in enumerate(p)]))]
    return worst
if __name__ == '__main__':
    mp.mp.dps = int(sys.argv[1]); u = refine33()
    for br in [(i, j) for i in (1, -1) for j in (1, -1)]:
        try: C = core_order20(br, u)
        except ValueError as e: print(br, e); continue
        print(br, 'labels', C['lab'], 'max|A| %.4g' % max(abs(v) for v in C['A'].ravel()), 'front 8 defect', mp.nstr(linear_rows(C, 8), 3), flush=True)
