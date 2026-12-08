"""The two halves and the join (CHECK.md, Sections 2 to 4).  Works for balls (B) and for balls with gradients (D)."""
from fractions import Fraction as Fr
from math import factorial
from ball import *
# ---------- polynomials: coefficient lists ----------
def mul(f, g):
    r = [Q(0)]*(len(f)+len(g)-1)
    for i, x in enumerate(f):
        for j, y in enumerate(g): r[i+j] = r[i+j]+x*y
    return r
def J(f): return [Q(0)]+[x*Fr(1, i+1) for i, x in enumerate(f)]
def sh(f, x): return mul([-x, Q(1)], f)                                     # (t-x) f
def lin(a, f, b, g):
    n = max(len(f), len(g)); f = f+[Q(0)]*(n-len(f)); g = g+[Q(0)]*(n-len(g)); return [a*x+b*y for x, y in zip(f, g)]
def ev(f, x):
    r = f[-1]
    for a in reversed(f[:-1]): r = r*x+a
    return r
def ap(nu, f):                                                             # functional (moments) on a polynomial
    for a in f[len(nu):]: assert not isinstance(a, D) and a.m == 0 == a.r
    return sum((n*a for n, a in zip(nu, f)), Q(0))
def powers(x, n):
    r = [Q(1)]
    for _ in range(n): r.append(r[-1]*x)
    return r
beta = lambda i, j: Fr(factorial(i)*factorial(j), factorial(i+j+1))          # int (1-t)^i t^j
def pair(g, f): return sum((a*b*beta(i, j) for i, a in enumerate(g) for j, b in enumerate(f)), Q(0))   # int g(1-t) f(t)
def qq(a): q = [Q(0), -a, Q(1)]; return q, mul(q, q), mul(q, [-a, Q(2)])    # q = t(t-a), q^2, q q'
LEG = [Q((-1)**(6+k)*factorial(6+k)//(factorial(k)**2*factorial(6-k))*k) for k in range(1, 7)]           # derivative of the shifted Legendre polynomial of degree 6
tL = [Q(0)]+LEG
def functional(kill, fixed, n=6):
    """moments 0..n (moment 0 := 0) of the functional on tP_(n-1) that kills the polynomials in `kill`, with fixed = {index: value}"""
    free = [k for k in range(1, n+1) if k not in fixed]; assert len(kill) == len(free)
    z = lambda f, k: f[k] if k < len(f) else Q(0)
    s = solve([[z(f, k) for k in free] for f in kill], [[-sum((z(f, k)*v for k, v in fixed.items()), Q(0))] for f in kill])
    nu = [Q(0)]*(n+1)
    for k, v in fixed.items(): nu[k] = Q(v)
    for k, x in zip(free, s): nu[k] = x[0]
    return nu
# ---------- left half: functionals and equations ----------
K1, K2, K3 = 6, 1, 3                                                        # normalized moments of nu_9, nu_10, nu_11
def left_functionals(a, x6, x8, x9, x10, x11):
    q, q2, qd = qq(a); Jq2 = J(q2); w = ev(Jq2, a)
    t7 = ev(Jq2, x6)/w; qx = ev(q, x8); t8 = (ev(Jq2, x8)-(x8-x6)*qx*qx)/w
    N = mul(mul([Q(0), Q(1)], [-a, Q(1)]), mul([-x6, Q(1)], [-x8, Q(1)]))
    l = [Q(0)]
    for (x, y, z), v in (((a, x6, x8), Q(1)), ((x6, a, x8), t7), ((x8, a, x6), t8)):
        p = mul([Q(0), Q(1)], mul([-y, Q(1)], [-z, Q(1)])); l = lin(Q(1), l, v/ev(p, x), p)
    V8 = [N, [Q(0)]+N, l]
    M = lambda V, x: [J(f) for f in V]+[sh(f, x) for f in V]
    g = M(V8, x9); nu9 = functional(g[:5], {K1: Q(1)}); E1 = ap(nu9, g[5])
    e = [ap(nu9, f) for f in V8]; f1 = lin(e[2], V8[0], -e[0], V8[2]); f2 = lin(e[2], V8[1], -e[1], V8[2])
    nu10 = functional(M([f1, f2], x10), {K1: Q(0), K2: Q(1)}); f5 = lin(ap(nu10, f2), f1, -ap(nu10, f1), f2)
    return dict(t7=t7, t8=t8, nu9=nu9, nu10=nu10, f5=f5, E=[E1, ap(nu9, tL), ap(nu10, tL)], V11=[J(f5), sh(f5, x11)], e=e, n10=[ap(nu10, f1), ap(nu10, f2)])
def omega(d, h8, rho, sig):
    q, q2, qd = qq(d); return [J(q2), sh(q2, h8), lin(Q(1), mul(qd, [Q(1), rho]), sig, q2)]
def linear_system(x, x11):
    a, x6, x8, x9, x10, d, h8, rho, sig = x; L = left_functionals(a, x6, x8, x9, x10, x11)
    return L['E']+[pair(w, f) for w in omega(d, h8, rho, sig) for f in L['V11']]
# ---------- a half system, stage by stage (Lemma 2) ----------
class Half:
    """A, c: tableau with entry 1 in every stage.  ann: (order, row, functional): row.w(A,C)1 = functional(w^) for |w| <= order."""
    def __init__(s, c2, c3, c4):
        al, be = c2/c4, c3/c4; z = Q(0); g = 6*al*be-4*(al+be)+3
        a32 = be*(be-al)/(2*al*(1-2*al)) if s.generic else Q(1)/(8*al)
        a42 = (1-al)*(al+be-1-(2*be-1)*(2*be-1))/(2*al*(be-al)*g) if s.generic else -1/(2*al)
        a43 = (1-2*al)*(1-al)*(1-be)/(be*(be-al)*g) if s.generic else Q(2)
        b2 = (2*be-1)/(12*al*(be-al)*(1-al)) if s.generic else z
        b3 = (1-2*al)/(12*be*(be-al)*(1-be)) if s.generic else Q(Fr(2, 3))
        b4 = g/(12*(1-al)*(1-be)) if s.generic else Q(Fr(1, 6))
        s.c = [z, c2, c3, c4, c4]
        s.A = [[], [c2], [(be-a32)*c4, a32*c4], [(1-a42-a43)*c4, a42*c4, a43*c4], [(1-b2-b3-b4)*c4, b2*c4, b3*c4, b4*c4]]
        one = Q(1); p = powers(c4, 7)
        s.ann = [(99, [one, z, z, z, z], [one]+[z]*6), (4, [z]*4+[one], p[:7]), (3, s.A[4]+[z], [p[k+1]*Fr(1, k+1) for k in range(7)])]
        s.zeta = []; s.g = g
    def add(s, j, x, nu, sigma=None):
        """Lemma 2: new stage of order j with node x and functional nu (moments 0..6, used up to degree j)"""
        rows = [r for r in s.ann if r[0] >= j-1]; m = len(rows); n = len(s.c); z = Q(0)
        def comb(target):                                                    # combination of rows with given functional on P_(j-1)
            c = solve([[r[2][k] for r in rows] for k in s.mom[j, m]], [[target[k]] for k in s.mom[j, m]])
            return [sum((c[l][0]*rows[l][1][i] for l in range(m)), z) for i in range(n)]
        if sigma is None: sigma = comb([nu[k+1]-x*nu[k] for k in range(j)])
        g = comb([nu[k+1]*Fr(1, k+1) for k in range(j)])
        tau = [z if (not isinstance(si, D) and si.m == 0 == si.r) else si/(x-ci) for si, ci in zip(sigma, s.c)]
        zeta = nu[0]+sum(tau, z); s.zeta.append(zeta)
        s.A.append([(g[i]+sum((tau[k]*s.A[k][i] for k in range(i+1, n)), z))/zeta for i in range(n)])
        s.c.append(x); s.ann = [(o, r+[z], f) for o, r, f in s.ann]+[(j, [-t for t in tau]+[zeta], nu)]
class Left(Half):
    generic = False                                                         # c_3 = c_4/2, weights 1/6, 0, 4/6, 1/6
    mom = {(4, 3): (0, 1, 2), (5, 3): (0, 1, 2), (5, 4): (0, 1, 2, 3), (6, 3): (0, 1, 2), (6, 4): (0, 1, 2, 3), (6, 5): (0, 1, 2, 3, 4)}
class Right(Half):
    generic = True
    mom = Left.mom
def nu6(a, x): k = (a-x)/x; p = powers(a, 5); return [Q(0), 1+k]+[m*p[m-1] for m in range(2, 7)]         # f'(a) + k f'(0)
def left_half(c2, x, x11, F=None):
    a, x6, x8, x9, x10 = x[:5]; F = F or left_functionals(a, x6, x8, x9, x10, x11); z = Q(0)
    L = Left(c2, a*Fr(1, 2), a); L.add(4, x6, nu6(a, x6)); pa = powers(a, 6)
    for y, t in ((x6, F['t7']), (x8, F['t8'])):
        n = len(L.c); L.add(5, y, [p-t*r for p, r in zip(powers(y, 6), pa)], [z]*4+[t*(y-a)]+[z]*(n-5))
    nu11 = functional(F['V11']+[tL], {K1: z, K2: z, K3: Q(1)}); L.nu11 = nu11
    for y, nu in ((x9, F['nu9']), (x10, F['nu10']), (x11, nu11)): L.add(6, y, nu)
    t = [z]*4+[Q(1), z]                                                     # the column t': t'_5 = 1, 0 on Z, all rows of order >= 5 annihilate it
    for o, r, f in L.ann[4:]: n = len(t); t.append(-sum((r[i]*t[i] for i in range(n)), z)/r[n])
    L.t = t; L.F = F; return L
def right_half(r2, r3, h6, x):
    d, h8, rho, sig = x[5:]; h7 = (d-h6)/(1+rho*h6); kap = h6*h7*sig-2*h8+d
    R = Right(r2*d, r3*d, d); R.add(4, h6, nu6(d, h6)); q, q2, qd = qq(d)
    G7 = sh(sh(qd, h6), h7); G8 = lin(Q(1), G7, kap, q2)
    n7 = functional([J(q2), q2, [Q(0)]+q2, G7], {5: Q(1)}, 5); n8 = functional([J(q2), sh(q2, h8), G8], {5: Q(0), 2: Q(1)}, 5)
    for y, nu in ((h7, n7), (h8, n8)): R.add(5, y, nu+[Q(0)])
    R.G7 = G7; return R
WL = [0, 4, 6, 7, 8, 9, 10]                                                 # stages 1,5,7,8,9,10,11
def join(L, R):
    """b u_i = (rho_i, e_i): returns rho, right parts of eta and t', f_i, left part of b (stage 5 of the right half of order 4)"""
    z = Q(0); rows = [r for r in R.ann if r[0] >= 5]; assert len(rows) == 3
    M = [[r[2][k] for k in (0, 4, 5)] for r in rows]; f = solve(M, [r[1] for r in rows])      # f_i = f[0][i] + f[1][i] s^4 + f[2][i] s^5
    fi = [[f[0][i], z, z, z, f[1][i], f[2][i]] for i in range(8)]
    y = [1-h for h in R.c]; pw = [powers(c, 6) for c in L.c]
    V = [[pw[j][k] for j in WL] for k in range(6)]+[[L.t[j] for j in WL]]; mon = lambda k: [z]*k+[Q(1)]
    u0 = [Q(1)]+[z]*5
    for p in fi: u0 = lin(Q(1), u0, Q(-1), p)
    rhs = [[pair(fi[i], mon(k+1))-y[i]*pair(fi[i], mon(k)) for i in range(8)]+[pair(u0, mon(k))] for k in range(6)]+[[z]*9]
    G = solve(V, rhs); rho = []
    for i in range(8):
        r = [z]*11
        for a, j in enumerate(WL): r[j] = G[a][i]/(L.c[j]-y[i])
        rho.append(r)
    b1 = [z]*11
    for a, j in enumerate(WL): b1[j] = G[a][8]+sum((rho[i][j] for i in range(8)), z)
    eta = [pair(fi[i], mon(0))-sum(rho[i], z) for i in range(8)]; tr = [-sum((rho[i][j]*L.t[j] for j in WL), z) for i in range(8)]
    return dict(rho=rho, eta=eta, tr=tr, f=fi, b1=b1, y=y, V=V)
def mix(v, th):                                                             # column entries after replacing stage 5 by (1-th) stage 5 + th stage 4
    v = list(v); v[4] = v[4]/(1-th); v[3] = v[3]-th*v[4]; return v
def nonlinear(L, R, th):
    S = join(L, R); e, t = mix(S['eta'], th), mix(S['tr'], th); z = Q(0)
    s = lambda w: sum((S['b1'][j]*L.t[j]*L.t[j]*w(L.c[j]) for j in WL), z)+sum((t[i]*t[i]/e[i]*w(S['y'][i]) for i in range(8)), z)
    return [t[0], s(lambda c: Q(1)), s(lambda c: c)]
