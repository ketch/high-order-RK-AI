"""The two halves, the join and the 17 equations (CHECK.md, Sections 2 to 5).  Works for balls (B) and for balls with gradients (D)."""
from fractions import Fraction as Fr
from math import factorial
from ball import *
z = Q(0); one = Q(1)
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
def pair(g, f): return sum((a*sum((b*beta[i][j] for j, b in enumerate(f)), z) for i, a in enumerate(g)), z)   # int g(1-t) f(t)
def qq(a): q = [z, -a, one]; return q, mul(q, q), mul(q, [-a, Q(2)])         # q = t(t-a), q^2, q q'
def d1(x, n=6): p = powers(x, n); return [z]+[k*p[k-1] for k in range(1, n+1)]                          # f'(x)
def d2(x, n=6): p = powers(x, n); return [z, z]+[k*(k-1)*p[k-2] for k in range(2, n+1)]                 # f''(x)
E1 = [z, one]+[z]*5; E2 = [z, z, Q(2)]+[z]*4                                # f'(0), f''(0)
def comb(*T): return [sum((c*f[k] for c, f in T), z) for k in range(7)]
def functional(kill, fixed):
    """functional on tP_5 (moments 0..6, moment 0 := 0) that kills the polynomials in `kill`, with fixed = {index: value}"""
    free = [k for k in range(1, 7) if k not in fixed]; assert len(kill) == len(free)
    s = solve([[f[k] for k in free] for f in kill], [[-sum((f[k]*v for k, v in fixed.items()), z)] for f in kill])
    nu = [z]*7
    for k, v in fixed.items(): nu[k] = Q(v) if not isinstance(v, (B, D)) else v
    for k, x in zip(free, s): nu[k] = x[0]
    return nu
def kernel(nus, n):
    """basis of the common kernel in tP_(n-1) (degree <= n); the solution proves that the functionals are independent"""
    m = len(nus); free = range(m+1, n+1); s = solve([[nu[k] for k in range(1, m+1)] for nu in nus], [[-nu[k] for k in free] for nu in nus])
    return [[z]+[s[i][j] for i in range(m)]+[Q(int(k == l)) for k in free] for j, l in enumerate(free)]
# ---------- functionals of the rows 7..11 ----------
def tail(n7, n8, n9, x10, x11, s):
    """stages 10, 11: functionals nu_10, nu_11, the polynomial f_5, B_6"""
    f1, f2 = kernel([n7, n8, n9], 5)
    n10 = functional([J(f1), J(f2), sh(f1, x10), sh(f2, x10)], {6: z, 1: one}); e1, e2 = ap(n10, f1), ap(n10, f2)
    f5 = [e2*u-e1*v for u, v in zip(f1, f2)]
    n11 = functional([J(f5), sh(f5, x11)], {6: z, 1: z, 3: one, 2: s})
    return dict(nu=[n7, n8, n9, n10, n11], f5=f5, e=(e1, e2), U6=kernel([n9, n10, n11], 6))
def left_functionals(a, x6, x8, x9, x10, x11, s):
    q, q2, qd = qq(a); Jq2 = J(q2); w = ev(Jq2, a); qx = ev(q, x8)
    t7 = ev(Jq2, x6)/w; t8 = (ev(Jq2, x8)-(x8-x6)*qx*qx)/w; pa = powers(a, 6)
    n7, n8 = ([z]+[u-t*v for u, v in zip(powers(x, 6)[1:], pa[1:])] for x, t in ((x6, t7), (x8, t8)))     # on tP
    V8 = kernel([n7, n8], 5); g = [J(f) for f in V8]+[sh(f, x9) for f in V8]
    n9 = functional(g[:5], {6: one}); r = tail(n7, n8, n9, x10, x11, s); r.update(t7=t7, t8=t8, E1=ap(n9, g[5])); return r
def right_functionals(C, ka, v, h9, h10, h11, s):
    D1, D2 = d1(C), d2(C)
    n7 = comb((one, D1), (ka, E1)); n8 = comb((C-h9, D2), (-h9*ka, E2), (-h9*v, E1)); n9 = comb((one, D2), (ka, E2), (v, E1))
    return tail(n7, n8, n9, h10, h11, s)
# ---------- a half system, stage by stage (Lemma 1) ----------
MOM = {3: (0, 1, 2), 4: (0, 1, 2, 3), 5: (0, 1, 2, 3, 4)}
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
        p = powers(c4, 7)
        s.ann = [(99, [one]+[z]*4, [one]+[z]*6), (4, [z]*4+[one], p[:7]), (3, s.A[4]+[z], [p[k+1]*Fr(1, k+1) for k in range(7)])]
        s.zeta = []
    def add(s, j, x, nu, nu0=z, sigma=None):
        """Lemma 1: new stage of order j with node x and functional nu (moments 1..6, used up to degree j; nu(1) = nu0)"""
        nu = [nu0]+nu[1:]; rows = [r for r in s.ann if r[0] >= j-1]; m = len(rows); n = len(s.c); K = MOM[m]
        def rowfor(target):                                                  # combination of rows with given functional on P_(j-1)
            c = solve([[r[2][k] for r in rows] for k in K], [[target[k]] for k in K])
            return [sum((c[l][0]*rows[l][1][i] for l in range(m)), z) for i in range(n)]
        if sigma is None: sigma = rowfor([nu[k+1]-x*nu[k] for k in range(j)])
        g = rowfor([nu[k+1]*Fr(1, k+1) for k in range(j)])
        tau = [z if (not isinstance(si, D) and si.m == 0 == si.r) else si/(x-ci) for si, ci in zip(sigma, s.c)]
        zeta = nu[0]+sum(tau, z); s.zeta.append(zeta)
        s.A.append([(g[i]+sum((tau[k]*s.A[k][i] for k in range(i+1, n)), z))/zeta for i in range(n)])
        s.c.append(x); s.ann = [(o, r+[z], f) for o, r, f in s.ann]+[(j, [-t for t in tau]+[zeta], nu)]
    def finish(s): n = len(s.c); s.A = [r+[z]*(n-len(r)) for r in s.A]; s.rows = [(r, f) for o, r, f in s.ann if o >= 5]; assert len(s.rows) == 6
def nu6(a, x): return comb((one, d1(a)), ((a-x)/x, E1))
def left_half(c2, x):
    a, x6, x8, x9, x10, x11, s = x; F = left_functionals(*x)
    L = Half(c2, a*Fr(1, 2), a, False); L.add(4, x6, nu6(a, x6)); nu = F['nu']
    for y, t, f in ((x6, F['t7'], nu[0]), (x8, F['t8'], nu[1])): n = len(L.c); L.add(5, y, f, 1-t, [z]*4+[t*(y-a)]+[z]*(n-5))
    for y, f in zip((x9, x10, x11), nu[2:]): L.add(6, y, f)
    L.finish(); L.F = F
    def extend(v, rows):                                                     # continue a column so that the rows annihilate it
        for r, f in rows: n = len(v); v = v+[-sum((r[i]*v[i] for i in range(n) if i not in ZL), z)/r[n]]
        return v
    L.t = extend([z]*4+[one, z], L.rows[1:]); L.h = extend([z]*7+[one], L.rows[3:]); return L
def right_half(x, y, r2):
    C, ka, v, h10, h11, s = x; h6, h9, r3, th = y; F = right_functionals(C, ka, v, h9, h10, h11, s); nu = F['nu']
    part = lambda h: C*(C-h)/(C-(1+ka)*h); h7, h8 = part(h6), part(h9)
    R = Half(r2*C, r3*C, C, True); R.add(4, h6, nu6(C, h6))
    for y_, f in ((h7, nu[0]), (h8, nu[1])): R.add(5, y_, f)
    for y_, f in ((h9, nu[2]), (h10, nu[3]), (h11, nu[4])): R.add(6, y_, f)
    R.finish(); R.F = F
    # stage 5 := (1-th) stage 5 + th stage 4 (same node): A -> S A S^-1, rows -> row S^-1
    w = 1/(1-th); col = lambda r: r[:3]+[r[3]-th*w*r[4], w*r[4]]+r[5:]
    A = [col(r) for r in R.A]; A[4] = [(1-th)*p+th*q for p, q in zip(A[4], A[3])]; A[4][4] = z; A[3][3] = A[3][4] = z; R.A = A    # exact zeros: column 5 of rows 4, 5 is 0
    R.rows = [(col(r), f) for r, f in R.rows]; return R
ZL = (1, 2, 3, 5); WL = (0, 4, 6, 7, 8, 9, 10)                             # stages 2,3,4,6 and 1,5,7,8,9,10,11
mon = lambda k: [z]*k+[one]
def join(L, R):
    """b u_i = (rho_i, e_i).  Returns f_i, rho_i, b1, eta and the right parts of t, h (unscaled)"""
    N = range(11); Minv = solve([[f[k] for k in range(6)] for r, f in R.rows], [[Q(int(i == j)) for j in range(6)] for i in range(6)])  # columns: dual basis g_k
    f = [[sum((Minv[k][l]*R.rows[l][0][i] for l in range(6)), z) for k in range(6)] for i in N]
    y = [1-h for h in R.c]; pw = [powers(L.c[j], 6) for j in WL]; V = [[p[k] for p in pw] for k in range(7)]
    mom = [[pair(f[i], mon(k)) for k in range(8)] for i in N]
    G = solve(V, [[mom[i][k+1]-y[i]*mom[i][k] for i in N]+[Fr(1, k+1)-sum((mom[i][k] for i in N), z)] for k in range(7)])
    rho = []; b1 = [z]*11
    for i in N:
        r = [z]*11
        for a, j in enumerate(WL): r[j] = G[a][i]/(L.c[j]-y[i])
        rho.append(r)
    for a, j in enumerate(WL): b1[j] = G[a][11]+sum((rho[i][j] for i in N), z)
    right = lambda v: [-sum((rho[i][j]*v[j] for j in WL), z) for i in N]
    return dict(f=f, rho=rho, b1=b1, y=y, V=V, g=Minv, eta=[mom[i][0]-sum(rho[i], z) for i in N], tr=right(L.t), hr=right(L.h))
def tree_equations(L, R, S):
    """six numbers (E), (H), (M)"""
    N = range(11); tau = [a/b for a, b in zip(S['tr'], S['eta'])]
    E = [sum((r[i]*tau[i] for i in N), z) for r, f in R.rows]
    H = sum((S['b1'][j]*L.h[j]*L.h[j] for j in WL), z)+sum((h*h/e for h, e in zip(S['hr'], S['eta'])), z)
    m = [sum((R.A[i][j]*R.c[j] for j in range(i)), z)-R.c[i]*R.c[i]*Fr(1, 2) for i in N]
    M = sum((m[i]*(sum((S['rho'][i][j]*L.t[j]*L.t[j] for j in WL), z)+tau[i]*S['tr'][i]) for i in N), z)
    return E, H, M
OMIT = 0                                                                    # omitted equation of (E): index of the row (0: e_1, 1..5: stages 7'..11')
def system(X, r2):
    """unknowns: a, x6, x8, x9, x10, x11, s | C, ka, v, h10, h11, s' | h6, h9, r3, theta"""
    L = left_half(X[0]*Fr(1, 3), X[:7]); R = right_half(X[7:13], X[13:], r2); S = join(L, R); E, H, M = tree_equations(L, R, S)
    return [L.F['E1']]+[pair(g, f) for g in R.F['U6'] for f in L.F['U6']]+[e for i, e in enumerate(E) if i != OMIT]+[H, M]
