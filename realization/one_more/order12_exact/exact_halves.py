"""The construction of realization/checks/one_more_order12_nonlinear/halves.py and certify.py (CHECK.md, Sections 2-4),
ported to exact arithmetic in any field (Fraction, flint.nmod, or a number-field class with + - * / and == 0).
Same formulas; only the ball-specific parts (pivoting by midpoints, enclosure asserts) are replaced by exact tests.
Set the field with set_field(conv), where conv maps an int or Fraction into the field."""
from fractions import Fraction as Fr
from math import factorial
Q = Fr
def set_field(conv):
    global Q; Q = conv
TOL = None
def iszero(x): return x == 0 if TOL is None else abs(x) < TOL
def solve(M, R):
    """exact Gauss-Jordan elimination, M X = R; raises ZeroDivisionError if M is singular"""
    n = len(M); M = [list(a)+list(b) for a, b in zip(M, R)]; w = len(M[0])
    for c in range(n):
        k = next((i for i in range(c, n) if not iszero(M[i][c])), None)
        if k is None: raise ZeroDivisionError('singular matrix')
        M[c], M[k] = M[k], M[c]
        p = M[c][c]; M[c] = [None]*(c+1)+[x/p for x in M[c][c+1:]]
        for i in range(n):
            if i != c:
                q = M[i][c]
                if iszero(q): M[i] = [None]*(c+1)+M[i][c+1:]; continue
                M[i] = [None]*(c+1)+[M[i][j]-q*M[c][j] for j in range(c+1, w)]
    return [row[n:] for row in M]
def mul(f, g):
    r = [Q(0)]*(len(f)+len(g)-1)
    for i, x in enumerate(f):
        for j, y in enumerate(g): r[i+j] = r[i+j]+x*y
    return r
def J(f): return [Q(0)]+[x*Q(Fr(1, i+1)) for i, x in enumerate(f)]
def sh(f, x): return mul([-x, Q(1)], f)
def lin(a, f, b, g):
    n = max(len(f), len(g)); f = f+[Q(0)]*(n-len(f)); g = g+[Q(0)]*(n-len(g)); return [a*x+b*y for x, y in zip(f, g)]
def ev(f, x):
    r = f[-1]
    for a in reversed(f[:-1]): r = r*x+a
    return r
def ap(nu, f):
    for a in f[len(nu):]: assert iszero(a)
    r = Q(0)
    for n, a in zip(nu, f): r = r+n*a
    return r
def powers(x, n):
    r = [Q(1)]
    for _ in range(n): r.append(r[-1]*x)
    return r
beta = lambda i, j: Fr(factorial(i)*factorial(j), factorial(i+j+1))
def pair(g, f):
    r = Q(0)
    for i, a in enumerate(g):
        for j, b in enumerate(f): r = r+a*b*Q(beta(i, j))
    return r
def qq(a): q = [Q(0), -a, Q(1)]; return q, mul(q, q), mul(q, [-a, Q(2)])
LEGI = [(-1)**(6+k)*factorial(6+k)//(factorial(k)**2*factorial(6-k))*k for k in range(1, 7)]
def tL(): return [Q(0)]+[Q(v) for v in LEGI]
def functional(kill, fixed, n=6):
    free = [k for k in range(1, n+1) if k not in fixed]; assert len(kill) == len(free)
    z = lambda f, k: f[k] if k < len(f) else Q(0)
    rhs = []
    for f in kill:
        r = Q(0)
        for k, v in fixed.items(): r = r-z(f, k)*Q(v)
        rhs.append([r])
    s = solve([[z(f, k) for k in free] for f in kill], rhs)
    nu = [Q(0)]*(n+1)
    for k, v in fixed.items(): nu[k] = Q(v)
    for k, x in zip(free, s): nu[k] = x[0]
    return nu
K1, K2, K3 = 6, 1, 3
def left_functionals(a, x6, x8, x9, x10, x11):
    q, q2, qd = qq(a); Jq2 = J(q2); w = ev(Jq2, a)
    t7 = ev(Jq2, x6)/w; qx = ev(q, x8); t8 = (ev(Jq2, x8)-(x8-x6)*qx*qx)/w
    N = mul(mul([Q(0), Q(1)], [-a, Q(1)]), mul([-x6, Q(1)], [-x8, Q(1)]))
    l = [Q(0)]
    for (x, y, z), v in (((a, x6, x8), Q(1)), ((x6, a, x8), t7), ((x8, a, x6), t8)):
        p = mul([Q(0), Q(1)], mul([-y, Q(1)], [-z, Q(1)])); l = lin(Q(1), l, v/ev(p, x), p)
    V8 = [N, [Q(0)]+N, l]
    M = lambda V, x: [J(f) for f in V]+[sh(f, x) for f in V]
    TL = tL()
    g = M(V8, x9); nu9 = functional(g[:5], {K1: Q(1)}); E1 = ap(nu9, g[5])
    e = [ap(nu9, f) for f in V8]; f1 = lin(e[2], V8[0], -e[0], V8[2]); f2 = lin(e[2], V8[1], -e[1], V8[2])
    nu10 = functional(M([f1, f2], x10), {K1: Q(0), K2: Q(1)}); f5 = lin(ap(nu10, f2), f1, -ap(nu10, f1), f2)
    return dict(t7=t7, t8=t8, nu9=nu9, nu10=nu10, f5=f5, E=[E1, ap(nu9, TL), ap(nu10, TL)], V11=[J(f5), sh(f5, x11)], e=e, n10=[ap(nu10, f1), ap(nu10, f2)])
def omega(d, h8, rho, sig):
    q, q2, qd = qq(d); return [J(q2), sh(q2, h8), lin(Q(1), mul(qd, [Q(1), rho]), sig, q2)]
def linear_system(x, x11):
    a, x6, x8, x9, x10, d, h8, rho, sig = x; L = left_functionals(a, x6, x8, x9, x10, x11)
    return L['E']+[pair(w, f) for w in omega(d, h8, rho, sig) for f in L['V11']]
class Half:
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
        s.ann = [(99, [one, z, z, z, z], [one]+[z]*6), (4, [z]*4+[one], p[:7]), (3, s.A[4]+[z], [p[k+1]*Q(Fr(1, k+1)) for k in range(7)])]
        s.zeta = []; s.g = g
    def add(s, j, x, nu, sigma=None):
        rows = [r for r in s.ann if r[0] >= j-1]; m = len(rows); n = len(s.c); z = Q(0)
        def comb(target):
            c = solve([[r[2][k] for r in rows] for k in s.mom[j, m]], [[target[k]] for k in s.mom[j, m]])
            out = []
            for i in range(n):
                v = z
                for l in range(m): v = v+c[l][0]*rows[l][1][i]
                out.append(v)
            return out
        if sigma is None: sigma = comb([nu[k+1]-x*nu[k] for k in range(j)])
        g = comb([nu[k+1]*Q(Fr(1, k+1)) for k in range(j)])
        tau = [z if iszero(si) else si/(x-ci) for si, ci in zip(sigma, s.c)]
        zeta = nu[0]
        for v in tau: zeta = zeta+v
        s.zeta.append(zeta)
        row = []
        for i in range(n):
            v = g[i]
            for k in range(i+1, n): v = v+tau[k]*s.A[k][i]
            row.append(v/zeta)
        s.A.append(row)
        s.c.append(x); s.ann = [(o, r+[z], f) for o, r, f in s.ann]+[(j, [-t for t in tau]+[zeta], nu)]
class Left(Half):
    generic = False
    mom = {(4, 3): (0, 1, 2), (5, 3): (0, 1, 2), (5, 4): (0, 1, 2, 3), (6, 3): (0, 1, 2), (6, 4): (0, 1, 2, 3), (6, 5): (0, 1, 2, 3, 4)}
class Right(Half):
    generic = True
    mom = Left.mom
def nu6(a, x): k = (a-x)/x; p = powers(a, 5); return [Q(0), 1+k]+[Q(m)*p[m-1] for m in range(2, 7)]
def left_half(c2, x, x11, F=None):
    a, x6, x8, x9, x10 = x[:5]; F = F or left_functionals(a, x6, x8, x9, x10, x11); z = Q(0)
    L = Left(c2, a*Q(Fr(1, 2)), a); L.add(4, x6, nu6(a, x6)); pa = powers(a, 6)
    for y, t in ((x6, F['t7']), (x8, F['t8'])):
        n = len(L.c); L.add(5, y, [p-t*r for p, r in zip(powers(y, 6), pa)], [z]*4+[t*(y-a)]+[z]*(n-5))
    nu11 = functional(F['V11']+[tL()], {K1: z, K2: z, K3: Q(1)}); L.nu11 = nu11
    for y, nu in ((x9, F['nu9']), (x10, F['nu10']), (x11, nu11)): L.add(6, y, nu)
    t = [z]*4+[Q(1), z]
    for o, r, f in L.ann[4:]:
        n = len(t); v = z
        for i in range(n): v = v+r[i]*t[i]
        t.append(-v/r[n])
    L.t = t; L.F = F; return L
def right_half(r2, r3, h6, x):
    d, h8, rho, sig = x[5:]; h7 = (d-h6)/(1+rho*h6); kap = h6*h7*sig-2*h8+d
    R = Right(r2*d, r3*d, d); R.add(4, h6, nu6(d, h6)); q, q2, qd = qq(d)
    G7 = sh(sh(qd, h6), h7); G8 = lin(Q(1), G7, kap, q2)
    n7 = functional([J(q2), q2, [Q(0)]+q2, G7], {5: Q(1)}, 5); n8 = functional([J(q2), sh(q2, h8), G8], {5: Q(0), 2: Q(1)}, 5)
    for y, nu in ((h7, n7), (h8, n8)): R.add(5, y, nu+[Q(0)])
    R.G7 = G7; return R
WL = [0, 4, 6, 7, 8, 9, 10]
def join(L, R):
    z = Q(0); rows = [r for r in R.ann if r[0] >= 5]; assert len(rows) == 3
    M = [[r[2][k] for k in (0, 4, 5)] for r in rows]; f = solve(M, [r[1] for r in rows])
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
    for a, j in enumerate(WL):
        v = G[a][8]
        for i in range(8): v = v+rho[i][j]
        b1[j] = v
    eta = []; tr = []
    for i in range(8):
        v = pair(fi[i], mon(0))
        for r in rho[i]: v = v-r
        eta.append(v)
        w = z
        for j in WL: w = w-rho[i][j]*L.t[j]
        tr.append(w)
    return dict(rho=rho, eta=eta, tr=tr, f=fi, b1=b1, y=y, V=V)
def mix(v, th):
    v = list(v); v[4] = v[4]/(1-th); v[3] = v[3]-th*v[4]; return v
def nonlinear(L, R, th, S=None):
    S = S or join(L, R); e, t = mix(S['eta'], th), mix(S['tr'], th); z = Q(0)
    def s(w):
        r = z
        for j in WL: r = r+S['b1'][j]*L.t[j]*L.t[j]*w(L.c[j])
        for i in range(8): r = r+t[i]*t[i]/e[i]*w(S['y'][i])
        return r
    return [t[0], s(lambda c: Q(1)), s(lambda c: c)]
def tableau(L, R, theta, S=None):
    """the 19-stage tableau (CHECK.md Section 4, as in certify.py): returns A (19 x 19 lists), b, nodes"""
    S = S or join(L, R); N = 19; z = Q(0)
    At = [[z]*N for _ in range(N)]; bt = S['b1']+[Q(1)]*8; eta = [Q(1)]*11+S['eta'][::-1]; nodes = L.c+S['y'][::-1]
    for i in range(11):
        for j in range(i): At[i][j] = L.A[i][j]
    Z = [1, 2, 3, 5]; V = S['V']; rhs = [[None]*8 for _ in range(7)]; AZ = []
    for i in range(8):
        rA = []
        for j in range(11):
            v = z
            for k in range(j+1, 11): v = v+S['rho'][i][k]*L.A[k][j]
            rA.append(v)
        A2 = [R.A[j][i] if j > i else z for j in range(8)]; AZ.append([-rA[j] for j in Z])
        for k in range(6):
            mon = [z]*(k+1)+[Q(Fr(1, k+1))]
            v = pair(S['f'][i], mon)
            for j in range(11): v = v-rA[j]*powers(L.c[j], k)[k]
            for j in range(8): v = v-A2[j]*powers(S['y'][j], k)[k]*S['eta'][j]
            for e, j in enumerate(Z): v = v-AZ[i][e]*powers(L.c[j], k)[k]
            rhs[k][i] = v
        v = z
        for j in WL: v = v-rA[j]*L.t[j]
        for j in range(8): v = v-A2[j]*S['tr'][j]
        rhs[6][i] = v
        for j in range(8): At[18-i][18-j] = A2[j]
    G = solve(V, rhs)
    for i in range(8):
        for e, j in enumerate(Z): At[18-i][j] = AZ[i][e]
        for e, j in enumerate(WL): At[18-i][j] = G[e][i]
    p4, p5 = 15, 14
    At[p4] = [u-theta/(1-theta)*v for u, v in zip(At[p4], At[p5])]; At[p5] = [v/(1-theta) for v in At[p5]]
    for r in At: r[p5] = (1-theta)*r[p5]+theta*r[p4]
    e5 = eta[p5]/(1-theta); eta[p4] = eta[p4]-theta*e5; eta[p5] = e5
    for i in range(11, 19): assert not iszero(eta[i]), 'eta zero'
    At = [[At[i][j]*eta[j]/eta[i] if j < i else At[i][j] for j in range(N)] for i in range(N)]; bt = [v*e for v, e in zip(bt, eta)]
    for i in range(N):
        for j in range(i, N):
            if (i, j) != (p5, p4): assert iszero(At[i][j]), ('upper', i, j)
    assert iszero(At[p5][p4]), 'a_(16,15) not zero'; At[p5][p4] = z
    return At, bt, nodes
