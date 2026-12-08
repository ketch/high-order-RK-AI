"""The two halves (12 and 13 stages), the join and the 18 equations (CHECK.md, Sections 2 to 5).
Works for balls (B) and for balls with gradients (D).  Adapted from ../order13_nonlinear/halves.py."""
from fractions import Fraction as Fr
from math import factorial
from ball import *
z = Q(0); one = Q(1); TOP = 8                                               # functionals: moments 0..7
# ---------- polynomials: coefficient lists ----------
def mul(f, g):
    r = [z]*(len(f)+len(g)-1)
    for i, x in enumerate(f):
        for j, y in enumerate(g): r[i+j] = r[i+j]+x*y
    return r
def J(f): return [z]+[x*Fr(1, i+1) for i, x in enumerate(f)]
def sh(f, x): return mul([-x, one], f)                                       # (t-x) f
def ev(f, x):
    r = f[-1]
    for a in reversed(f[:-1]): r = r*x+a
    return r
def ap(nu, f): assert len(f) <= len(nu); return sum((n*a for n, a in zip(nu, f)), z)                     # functional (moments) on a polynomial
def powers(x, n):
    r = [one]
    for _ in range(n): r.append(r[-1]*x)
    return r
beta = [[Fr(factorial(i)*factorial(j), factorial(i+j+1)) for j in range(12)] for i in range(12)]         # int (1-t)^i t^j
def pair(g, f): return sum((a*sum((b*beta[i][j] for j, b in enumerate(f)), z) for i, a in enumerate(g)), z)   # B(g,f) = int g(1-t) f(t)
mon = lambda k: [z]*k+[one]
KPOL = [Q(i) for i in (0, 1, -27, 225, -825, 1485, -1287, 429)]                             # K = t L/56, L: derivative of the shifted Legendre polynomial of degree 7
def der(x, i):                                                               # f^(i)(x)
    p = powers(x, TOP-1); return [z if k < i else factorial(k)//factorial(k-i)*p[k-i] for k in range(TOP)]
def der0(i): return [Q(factorial(i)) if k == i else z for k in range(TOP)]   # f^(i)(0)
def comb(*T): return [sum((c*f[k] for c, f in T), z) for k in range(TOP)]
def functional(kill, fixed, n):
    """functional on tP_(n-1) (moments 1..n, moment 0 := 0) that kills the polynomials in `kill`, with fixed = {index: value}"""
    free = [k for k in range(1, n+1) if k not in fixed]; assert len(kill) == len(free); at = lambda f, k: f[k] if k < len(f) else z
    s = solve([[at(f, k) for k in free] for f in kill], [[-sum((at(f, k)*v for k, v in fixed.items()), z)] for f in kill])
    nu = [z]*TOP
    for k, v in fixed.items(): nu[k] = v
    for k, x in zip(free, s): nu[k] = x[0]
    return nu
def kernel(nus, n):
    """basis of the common kernel in tP_(n-1) (degree <= n); the solution proves that the functionals are independent"""
    m = len(nus); free = range(m+1, n+1); s = solve([[nu[k] for k in range(1, m+1)] for nu in nus], [[-nu[k] for k in free] for nu in nus])
    return [[z]+[s[i][j] for i in range(m)]+[Q(int(k == l)) for k in free] for j, l in enumerate(free)]
# ---------- right half: polynomials and functionals that do not depend on the nodes x_i ----------
def right_polys(c, D):
    e = -12*(D+1); v0 = [z, one, z, e/(6*c*c), -e/(6*c*c*c), e/(20*c*c*c*c)]; om = J(v0); g = 12*D*(D+1)/(c*c)
    n11 = comb((one, der(c, 3)), (D, der0(3)), (g, der0(1)))
    return dict(e=e, v0=v0, om=om, g=g, n11=n11, EK=ap(n11, KPOL))                                       # equation (1): nu_11(K) = 0
def right_last(P, w):
    """stages 12, 13: nu kills om, J om, s om, K, (s-w)v0; modulo nu_11 (moment 1 := 0); equation: nu((s-w) s v0) = 0"""
    om, v0 = P['om'], P['v0']; nu = functional([om, J(om), [z]+om, KPOL, sh(v0, w)], {1: z, 7: one}, 7); return nu, ap(nu, sh([z]+v0, w))
# ---------- left half: functionals ----------
def left_functionals(d, k, w0, w0p, w1, w2, w3, s0, om):
    pd, pk, p0, p0p, p1, p2 = (powers(x, TOP-1) for x in (d, k, w0, w0p, w1, w2)); r = k/d; t7 = r*r*r*(6*r*r-15*r+10)
    n7 = [x-t7*y for x, y in zip(pk, pd)]
    E8 = ev(J(mul(mul([z, one], [-d, one]), mul([-d*Fr(1, 2), one], [-k, one]))), w0)                    # equation (2)
    g1, g2 = kernel([n7, p0, p0p], 5); a1, a2 = J(g1), J(g2)                                             # B_5 after stage 9
    (u0,), (u1,) = solve([[ev(a1, w0), ev(a1, w0p)], [ev(a2, w0), ev(a2, w0p)]], [[ev(a1, w1)], [ev(a2, w1)]])
    L1 = [x-u0*y-u1*v for x, y, v in zip(p1, p0, p0p)]
    e1, e2 = ev(g1, w1), ev(g2, w1); f5 = [e2*x-e1*y for x, y in zip(g1, g2)]; a5 = J(f5)                # B_5 after stage 10
    s1 = (ev(a5, w2)-s0*ev(a5, w0))/ev(a5, w0p); L2 = [x-s0*y-s1*v for x, y, v in zip(p2, p0, p0p)]
    n12 = [pair(om, mon(i)) for i in range(TOP)]
    B6 = kernel([L1, L2], 6); E12 = [ap(n12, J(f)) for f in B6]+[ap(n12, sh(f, w3)) for f in B6]         # equations (3) to (10)
    return dict(n7=n7, t7=t7, L1=L1, L2=L2, n12=n12, u=(u0, u1), s=(s0, s1), E=[E8]+E12, e=(e1, e2), f5=f5, a5=a5)
# ---------- a half system, stage by stage (Lemma A) ----------
class Half:
    """A, c: tableau with entry 1 in every stage.  ann: (order, row, functional): row.w(A,C)1 = functional(w^) for |w| <= order."""
    def __init__(s, c2, c3, c4, generic):
        al, be = c2/c4, c3/c4; g = 6*al*be-4*(al+be)+3; s.g = g
        if generic:
            a32 = be*(be-al)/(2*al*(1-2*al)); a42 = (1-al)*(al+be-1-(2*be-1)*(2*be-1))/(2*al*(be-al)*g); a43 = (1-2*al)*(1-al)*(1-be)/(be*(be-al)*g)
            b2 = (2*be-1)/(12*al*(be-al)*(1-al)); b3 = (1-2*al)/(12*be*(be-al)*(1-be)); b4 = g/(12*(1-al)*(1-be))
        else: a32, a42, a43, b2, b3, b4 = 1/(8*al), -1/(2*al), Q(2), z, Q(Fr(2, 3)), Q(Fr(1, 6))                # c_3 = c_4/2
        s.c = [z, c2, c3, c4, c4]
        s.A = [[], [c2], [(be-a32)*c4, a32*c4], [(1-a42-a43)*c4, a42*c4, a43*c4], [(1-b2-b3-b4)*c4, b2*c4, b3*c4, b4*c4]]
        p = powers(c4, TOP)
        s.ann = [(99, [one]+[z]*4, [one]+[z]*(TOP-1)), (4, [z]*4+[one], p[:TOP]), (3, s.A[4]+[z], [p[k+1]*Fr(1, k+1) for k in range(TOP)])]
        s.zeta = []
    def add(s, j, x, nu, tau=None, skip=0):
        """Lemma A: new stage of order j with node x and functional nu (moments 0..j are used).  skip: do not use the last `skip` rows"""
        ann = s.ann[:len(s.ann)-skip]; rows = [r for r in ann if r[0] >= j-1]; m = len(rows); n = len(s.c); assert m <= j
        def rowfor(target):                                                  # combination of rows with given functional on P_(j-1)
            c = solve([[r[2][k] for r in rows] for k in range(m)], [[target[k]] for k in range(m)])
            return [sum((c[l][0]*rows[l][1][i] for l in range(m)), z) for i in range(n)]
        if tau is None:
            sigma = rowfor([nu[k+1]-x*nu[k] for k in range(j)])
            tau = [z if (not isinstance(si, D) and si.m == 0 == si.r) else si/(x-ci) for si, ci in zip(sigma, s.c)]
        else: tau = [tau.get(i, z) for i in range(n)]                        # tau given by hand, as a formula
        g = rowfor([nu[k+1]*Fr(1, k+1) for k in range(j)])
        zeta = nu[0]+sum(tau, z); s.zeta.append(zeta)
        s.A.append([(g[i]+sum((tau[k]*s.A[k][i] for k in range(i+1, n)), z))/zeta for i in range(n)])
        s.c.append(x); s.ann = [(o, r+[z], f) for o, r, f in s.ann]+[(j, [-t for t in tau]+[zeta], nu)]
    def finish(s, count): n = len(s.c); s.A = [r+[z]*(n-len(r)) for r in s.A]; s.rows = [(r, f) for o, r, f in s.ann if o >= 6]; assert len(s.rows) == count
def nu6(a, x): return comb((one, der(a, 1)), ((a-x)/x, der0(1)))
ZL = tuple(range(1, 7)); WL = (0, 7, 8, 9, 10, 11); NL, NR = 12, 13          # Z = stages 2..7; stages 1, 8..12
def left_half(c2, X, om):
    d, k, w0, w0p, w1, w2, w3, s0 = X; F = left_functionals(*X, om); L = Half(c2, d*Fr(1, 2), d, False)
    L.add(4, k, nu6(d, k)); L.add(5, k, F['n7'], {4: F['t7']})
    for w in (w0, w0p): L.add(5, w, powers(w, TOP-1), {})
    L.add(6, w1, F['L1'], {7: F['u'][0], 8: F['u'][1]}); L.add(6, w2, F['L2'], {7: F['s'][0], 8: F['s'][1]}); L.add(7, w3, F['n12']); L.finish(4); L.F = F
    L.t = []
    for v in ([one, z], [z, one]):                                           # t_1, t_2: 0 on Z and at stage 1, (1,0), (0,1) at stages 8, 9, annihilated by the rows 10, 11, 12
        v = [z]*7+v
        for r, f in L.rows[1:]: n = len(v); v = v+[-sum((r[i]*v[i] for i in range(7, n)), z)/r[n]]
        L.t.append(v)
    return L
def partner(c, D, x): return c*(c-x)/(c-(1+D)*x)
def right_half(c, D, w, wp, H):
    r2, r3, x6, x8, x10, th = H; P = right_polys(c, D); x7, x9, x11 = (partner(c, D, x) for x in (x6, x8, x10))
    d1, d2, d3 = der(c, 1), der(c, 2), der(c, 3); o1, o2, o3 = der0(1), der0(2), der0(3); g = P['g']
    n7 = comb((one, d1), (D, o1)); n8 = comb((c-x9, d2), (-x9*D, o2)); n9 = comb((one, d2), (D, o2)); n10 = comb((c-x11, d3), (-x11*D, o3), (-x11*g, o1))
    n12, e12 = right_last(P, w); n13, e13 = right_last(P, wp)
    R = Half(r2*c, r3*c, c, True); R.add(4, x6, nu6(c, x6))
    for o, x, n in ((5, x7, n7), (5, x8, n8), (6, x9, n9), (6, x10, n10), (7, x11, P['n11']), (7, w, n12)): R.add(o, x, n)
    R.add(7, wp, n13, skip=1); R.finish(6); R.P = P; R.nu = [n7, n8, n9, n10, P['n11'], n12, n13]; R.E = [e12, e13]
    # stage 5 := (1-th) stage 5 + th stage 4 (same node): A -> S A S^-1, rows -> row S^-1
    u = 1/(1-th); col = lambda r: r[:3]+[r[3]-th*u*r[4], u*r[4]]+r[5:]
    A = [col(r) for r in R.A]; A[4] = [(1-th)*p+th*q for p, q in zip(A[4], A[3])]; A[4][4] = z; A[3][3] = A[3][4] = z; R.A = A    # exact zeros: column 5 of rows 4, 5 is 0
    R.rows = [(col(r), f) for r, f in R.rows]; return R
GM = (0, 1, 3, 4, 5, 6)                                                     # monomials of the dual basis g_k (s^2 left out: g_k is defined modulo om)
def join(L, R):
    """b u_i = (rho_i, e_i).  Returns f_i, rho_i, b1, eta and the right parts of t_1, t_2 (unscaled)"""
    N = range(NR); Minv = solve([[f[k] for k in GM] for r, f in R.rows], [[Q(int(i == j)) for j in range(6)] for i in range(6)])
    g = [[z]*7 for _ in range(6)]                                            # g[l]: dual basis
    for a, k in enumerate(GM):
        for l in range(6): g[l][k] = Minv[a][l]
    f = [[sum((g[l][k]*R.rows[l][0][i] for l in range(6)), z) for k in range(7)] for i in N]
    y = [1-h for h in R.c]; pw = [powers(L.c[j], 5) for j in WL]; V = [[p[k] for p in pw] for k in range(6)]
    mom = [[pair(f[i], mon(k)) for k in range(7)] for i in N]
    G = solve(V, [[mom[i][k+1]-y[i]*mom[i][k] for i in N]+[Fr(1, k+1)-sum((mom[i][k] for i in N), z)] for k in range(6)])
    rho = []; b1 = [z]*NL
    for i in N:
        r = [z]*NL
        for a, j in enumerate(WL): r[j] = G[a][i]/(L.c[j]-y[i])
        rho.append(r)
    for a, j in enumerate(WL): b1[j] = G[a][NR]+sum((rho[i][j] for i in N), z)
    right = lambda v: [-sum((rho[i][j]*v[j] for j in WL), z) for i in N]
    return dict(f=f, g=g, rho=rho, b1=b1, y=y, V=V, eta=[mom[i][0]-sum(rho[i], z) for i in N], tr=[right(t) for t in L.t])
PAIRS = ((0, 0), (0, 1), (1, 1))
def tree_equations(L, R, S):
    """(13)-(15): sum b t_i t_j;  (16)-(18): sum b c t_i t_j"""
    out = []
    for p in (0, 1):
        for i, j in PAIRS:
            s = sum((S['b1'][l]*L.t[i][l]*L.t[j][l]*(L.c[l] if p else one) for l in WL[1:]), z)
            out.append(s+sum((S['tr'][i][l]*S['tr'][j][l]*(S['y'][l] if p else one)/S['eta'][l] for l in range(NR)), z))
    return out
NAMES = "d k w0 w0' w1 w2 w3 s0 c D w w' r2 r3 x6 x8 x10 theta".split()
def build(X, ratio=Fr(1, 3)):
    """c_2 = ratio d"""
    c, D_ = X[8:10]; R = right_half(c, D_, X[10], X[11], X[12:]); L = left_half(X[0]*ratio, X[:8], R.P['om']); return L, R, join(L, R)
def system(X):
    L, R, S = build(X); return [R.P['EK']]+L.F['E']+R.E+tree_equations(L, R, S)
