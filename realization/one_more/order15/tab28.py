"""28 stages: left half type P' (14 stages, Z = 2..8, 11), right half I alpha (14 reflected stages).  Generic arithmetic of core.py.
u = x, w, al, w3, w4, a4, c, D, X  (nine equations lin9);  hidden: r2, r3, x6, x8, x10, th (right), c2/d, thL (left)."""
import core
from core import *
from tab29 import Half, TOL
RATIO = {}
def ratios(case):
    """x/d, k/d, y/d : zero of the polynomial of degree 14 (NOTES.md), computed with 400 digits"""
    from mpmath import mp, mpf, workdps, polyval
    with workdps(400):
        co = [250000, -2720000, 13914000, -44001000, 95712800, -151248000, 179000760, -161240040, 111164817, -58423320, 23060256, -6634368, 1316160, -161280, 9216][::-1]; dc = [c*(14-i) for i, c in enumerate(co[:-1])]
        x = mpf('1.31007100004995') if case == 0 else mpf('1.02538122293959')
        for _ in range(12): x = x-polyval(co, x)/polyval(dc, x)
        k = x*(x-1)*(4*x-5)/(6*x*x-15*x+10); a = k**3*(6*k*k-15*k+10); dF = lambda t, i: (2+i)*t**(1+i)*(t-x)**2+2*t**(2+i)*(t-x); lam = [dF(k, i)-a*dF(mpf(1), i) for i in (0, 1)]; r = (x, k, lam[1]/lam[0])
    return tuple(float(a) for a in r) if isinstance(core.ONE, float) else tuple(+a for a in r)
def left_fun(u, case):
    x, w, al, w3, w4, a4 = u[:6]
    key = (case, str(type(core.ONE)), getattr(getattr(core.ONE, 'context', None), 'prec', 0))
    if key not in RATIO: RATIO[key] = ratios(case)
    X, K, Y = RATIO[key]; d = x/X; y = Y*d; k = K*d; a = mul([-x, core.ONE], [-y, core.ONE]); F5 = J(mul([0*core.ONE, 0*core.ONE, core.ONE], mul(a, a))); be = (ev(F5, w)-al*ev(F5, x))/ev(F5, y)
    ze = lin((core.ONE, I_(w)), (-al, I_(x)), (-be, I_(y))); Ex, Ey, Ew = E_(x), E_(y), E_(w); base = mul(mul([0*core.ONE, core.ONE], a), [-w, core.ONE]); f = [base, [0*core.ONE]+base, [0*core.ONE]*2+base]; z = [ap(ze, g) for g in f]
    p = max(range(3), key=lambda i: size(z[i])); B6 = [lin((z[p], f[i]), (-z[i], f[p])) for i in range(3) if i != p]; A, B = J(B6[0]), J(B6[1])
    s = solve([[ev(A, x), ev(A, y)], [ev(B, x), ev(B, y)]], [[ev(A, w3)], [ev(B, w3)]]); a3, b3 = s[0][0], s[1][0]; f6 = lin((ev(B6[1], w3), B6[0]), (-ev(B6[0], w3), B6[1])); A = J(f6); b4 = (ev(A, w4)-a4*ev(A, x))/ev(A, y)
    live = [(x, core.ONE, 0*core.ONE), (y, 0*core.ONE, core.ONE), (w, al, be), (w3, a3, b3), (w4, a4, b4)]; nus = [lin((core.ONE, E_(n)), (-p_, Ex), (-q_, Ey)) for n, p_, q_ in live[2:]]
    return dict(x=x, y=y, w=w, d=d, k=k, al=al, be=be, ze=ze, nus=nus, live=live, U7=kernel(nus, 7))
def right_fun(u):
    c, D, X = u[6:9]; e = -12*(D+1); v0 = [0*core.ONE, core.ONE, 0*core.ONE, e/(6*c*c), -e/(6*c*c*c), e/(20*c*c*c*c)]; om = J(v0); g = 12*D*(D+1)/(c*c); n11 = lin((core.ONE, der(c, 3)), (D, der0(3)), (g, der0(1)))
    return dict(c=c, D=D, X=X, v0=v0, om=om, g=g, n11=n11)
def weight(nu):
    g = [0*core.ONE]+[x[0] for x in solve([[core.BE[i][j] for j in range(1, 8)] for i in range(1, 8)], [[nu[i]] for i in range(1, 8)])]
    if exact(core.ONE): return g
    m = max(map(abs, g)); return [x/m for x in g]
def complement(G, g):
    """elements of the basis G (reduced: one free coefficient each) that complete g to a basis"""
    free = [max(range(8), key=lambda k: size(x[k]) if all(size(y[k]) == 0 for y in G if y is not x) else -1) for x in G]; k = max(range(len(G)), key=lambda i: size(g[free[i]])); return [G[i] for i in range(len(G)) if i != k]
def lin9(u, case):
    F, R = left_fun(u, case), right_fun(u); g = weight(R['n11']); H = complement(F['U7'], g); om, X = R['om'], R['X']; n = [max(map(size, h)) for h in H]; n = n if not exact(core.ONE) else [1]*3
    return [ap(nu, g) for nu in F['nus']]+[pair(J(om), h)/q for h, q in zip(H, n)]+[pair(sh(om, X), h)/q for h, q in zip(H, n)]
def omegas(F, R, sqrt):
    """nodes of 12', 13' and their functionals; None if the nodes are not real"""
    g = weight(R['n11']); H = complement(F['U7'], g); om, v0, X = R['om'], R['v0'], R['X']; a = [pair(om, h) for h in H]; b = None; p = max(range(3), key=lambda i: size(a[i])); N2 = [lin((a[p], H[i]), (-a[i], H[p])) for i in range(3) if i != p]
    A = [[pair([0*core.ONE]*k+v0, h) for h in N2] for k in range(3)]; dt = lambda i, j: A[i][0]*A[j][1]-A[i][1]*A[j][0]; q2, q1, q0 = dt(0, 1), dt(0, 2), dt(1, 2); disc = q1*q1-4*q2*q0; r = sqrt(disc)
    if r is None: return None
    out = []
    for o in ((q1+r)/(2*q2), (q1-r)/(2*q2)): y = [A[1][i]-o*A[0][i] for i in (0, 1)]; h = lin((y[1], N2[0]), (-y[0], N2[1])); out.append((o, h))
    return out, H[p]
def left_half(F, c2r, thL=None):
    """thL None: determined by zeta n^2 = 0"""
    one = core.ONE; z = 0*one; L = Half(); d, k, x, y, w = (F[q] for q in 'dkxyw'); al = c2r; L.c = [z, al*d, d/2, d, d]
    L.A = [[], [al*d], [d/2-d/(8*al), d/(8*al)], [d+d/(2*al)-2*d, -d/(2*al), 2*d], [d/6, z, 2*d/3, d/6]]; L.ann = [(99, [one, z, z, z, z], [one]+[z]*TOP), (4, [z]*4+[one], E_(d)), (3, L.A[4]+[z], I_(d))]
    L.add(4, k, lin((one, der(d, 1)), ((d-k)/k, der0(1)))); r = k/d; a = r*r*r*(6*r*r-15*r+10); L.add(5, k, lin((one, E_(k)), (-a, E_(d)))); q = [z, -d, one]; u4 = mul([-k, one], mul(q, [-d, 2*one])); Ix = I_(x); h8 = ap(Ix, [z]+u4)/ap(Ix, u4); L.add(5, h8, Ix)
    L.add(6, x, E_(x)); L.add(6, y, E_(y)); L.add(6, w, F['ze'])
    for nu, (n, p, q) in zip(F['nus'], F['live'][2:]): L.add(7, n, nu)
    N = len(L.c); A = [r+[z]*(N-len(r)) for r in L.A]; nc = [A[i][1] for i in range(N)]; zr = [r[1] for r in L.ann if r[0] == 6 and size(r[1][10]) > 0 and all(size(v) == 0 for v in r[1][11:])][0]; s0 = sum((zr[i]*nc[i]*nc[i] for i in range(N)), z)
    th = s0/(zr[4]*nc[3]*nc[3]) if thL is None else thL; u = one/(1-th); col = lambda r: r[:3]+[r[3]-th*u*r[4], u*r[4]]+r[5:]; A = [col(r) for r in A]; A[4] = [(1-th)*p+th*q for p, q in zip(A[4], A[3])]
    for i in (3, 4):
        for j in range(i, N): A[i][j] = z
    L.A = [A[i][:i] for i in range(N)]; L.ann = [(o, col(r), f) for o, r, f in L.ann]; zr = col(zr); nc = [L.A[i][1] if i > 1 else z for i in range(N)]; L.zn2 = sum((zr[i]*nc[i]*nc[i] for i in range(N)), z); L.th = th; L.h8 = h8; return L
def partner(c, D, x): return c*(c-x)/(c-(1+D)*x)
def right_half(R0, oms, g14, hid):
    r2, r3, x6, x8, x10 = hid; c, D, X, g = R0['c'], R0['D'], R0['X'], R0['g']; one = core.ONE; R = Half(); al, be = r2, r3; gg = 6*al*be-4*(al+be)+3; z = 0*one
    a32 = be*(be-al)/(2*al*(1-2*al)); a42 = (1-al)*(al+be-1-(2*be-1)*(2*be-1))/(2*al*(be-al)*gg); a43 = (1-2*al)*(1-al)*(1-be)/(be*(be-al)*gg)
    b2 = (2*be-1)/(12*al*(be-al)*(1-al)); b3 = (1-2*al)/(12*be*(be-al)*(1-be)); b4 = gg/(12*(1-al)*(1-be))
    R.c = [z, al*c, be*c, c*one, c*one]; R.A = [[], [al*c], [(be-a32)*c, a32*c], [(1-a42-a43)*c, a42*c, a43*c], [(1-b2-b3-b4)*c, b2*c, b3*c, b4*c]]
    R.ann = [(99, [one, z, z, z, z], [one]+[z]*TOP), (4, [z]*4+[one], E_(c)), (3, R.A[4]+[z], I_(c))]; d1, d2, d3 = der(c, 1), der(c, 2), der(c, 3); o1, o2, o3 = der0(1), der0(2), der0(3); x7, x9, x11 = (partner(c, D, t) for t in (x6, x8, x10))
    R.add(4, x6, lin((one, d1), ((c-x6)/x6, o1))); R.add(5, x7, lin((one, d1), (D, o1))); R.add(5, x8, lin((c-x9, d2), (-x9*D, o2))); R.add(6, x9, lin((one, d2), (D, o2))); R.add(6, x10, lin((c-x11, d3), (-x11*D, o3), (-x11*g, o1))); R.add(7, x11, R0['n11'])
    fun = lambda h: [pair(mon(k), h) for k in range(TOP+1)]
    for o, h in oms: R.add(7, o, fun(h))
    R.add(7, X, fun(g14)); return R
