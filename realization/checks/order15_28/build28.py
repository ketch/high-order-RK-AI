"""The construction of CHECK.md (Sections 3 to 6) for numbers of type I (intervals) or G (intervals with gradients).
Polynomials: coefficient lists.  Functionals on P_7: lists of the 8 values on 1, t, ..., t^7.  Stages are numbered from 0 in the code."""
from fractions import Fraction as Fr
from math import factorial
from iv import *
Z0, ONE = ZERO, iv(1)
def mul(f, g):
    r = [Z0]*(len(f)+len(g)-1)
    for i, a in enumerate(f):
        for j, b in enumerate(g): r[i+j] = r[i+j]+a*b
    return r
def prod(*F):
    r = [ONE]
    for f in F: r = mul(r, f)
    return r
T = [Z0, ONE]
def lin(x): return [-x, ONE]                                                  # t - x
def J(f): return [Z0]+[a*Fr(1, i+1) for i, a in enumerate(f)]
def dif(f): return [a*i for i, a in enumerate(f)][1:]
def ev(f, x):
    r = f[-1]
    for a in reversed(f[:-1]): r = r*x+a
    return r
def pw(x, n):
    r = [ONE]
    for _ in range(n): r.append(r[-1]*x)
    return r
def dot(a, b): return sum((p*q for p, q in zip(a, b)), Z0)
def ap(nu, f): assert len(f) <= len(nu); return dot(nu, f)
def comb(*S): return [sum((c*f[k] for c, f in S), Z0) for k in range(max(len(f) for c, f in S))]
def E_(x): return pw(x, 7)                                                     # f(x)
def I_(x): p = pw(x, 8); return [p[k+1]*Fr(1, k+1) for k in range(8)]          # int_0^x f
def der(x, i): p = pw(x, 7); return [Z0 if k < i else p[k-i]*(factorial(k)//factorial(k-i)) for k in range(8)]
def der0(i): return [iv(factorial(i)) if k == i else Z0 for k in range(8)]
beta = [[Fr(factorial(i)*factorial(j), factorial(i+j+1)) for j in range(8)] for i in range(8)]     # int_0^1 (1-t)^i t^j dt
def pair(g, f): return sum((a*sum((b*beta[i][j] for j, b in enumerate(f)), Z0) for i, a in enumerate(g)), Z0)     # B(g,f)
def weight_matrix():
    """exact inverse of (beta_ij), i, j = 1..7"""
    M = [[beta[i][j] for j in range(1, 8)]+[Fr(int(i == j)) for j in range(1, 8)] for i in range(1, 8)]
    for c in range(7):
        k = next(i for i in range(c, 7) if M[i][c] != 0); M[c], M[k] = M[k], M[c]; M[c] = [v/M[c][c] for v in M[c]]
        for i in range(7):
            if i != c: M[i] = [u-M[i][c]*v for u, v in zip(M[i], M[c])]
    return [r[7:] for r in M]
WM = weight_matrix()
# fixed choices (any choice for which the numbers NZ below are not 0 is allowed); set by choose()
PICK = dict(z=0, ga=7, om=0)
# ---------- left half: numbers and functionals ----------
def left_functionals(xi, x, w, al, w3, w4, a4):
    F = dict(x=x, w=w, w3=w3, w4=w4, al=al, a4=a4); d = x/xi; q = prod(T, lin(d)); qq = mul(q, dif(q)); q2 = mul(q, q)
    kd = ev(J(J(qq)), x); k = ev(J(J([Z0]+qq)), x)/kd                                                       # J J((t-k)qq') (x) = 0
    a = ev(J(q2), k)/ev(J(q2), d); n7 = comb((ONE, E_(k)), (-a, E_(d))); Q = prod(T, T, lin(x), lin(x))
    lam = [ap(n7, dif([Z0]*i+Q)) for i in range(3)]; y = lam[1]/lam[0]
    F5 = prod(Q, lin(y), lin(y)); JF = J(F5); be = (ev(JF, w)-al*ev(JF, x))/ev(JF, y); ze = comb((ONE, I_(w)), (-al, I_(x)), (-be, I_(y)))
    base = prod(T, lin(x), lin(y), lin(w)); f = [[Z0]*i+base+[Z0]*(2-i) for i in range(3)]; z = [ap(ze, g) for g in f]; p = PICK['z']
    g1, g2 = [comb((z[p], f[i]), (-z[i], f[p])) for i in range(3) if i != p]                                 # B_6 after stage 12
    A1, A2 = J(g1), J(g2); s = solve([[ev(A1, x), ev(A1, y)], [ev(A2, x), ev(A2, y)]], [[ev(A1, w3)], [ev(A2, w3)]]); a3, b3 = s[0][0], s[1][0]
    e1, e2 = ev(g1, w3), ev(g2, w3); f6 = comb((e2, g1), (-e1, g2)); A6 = J(f6); b4 = (ev(A6, w4)-a4*ev(A6, x))/ev(A6, y)
    live = [(w, al, be), (w3, a3, b3), (w4, a4, b4)]; nus = [comb((ONE, E_(n)), (-p_, E_(x)), (-q_, E_(y))) for n, p_, q_ in live]
    s = solve([nu[1:4] for nu in nus], [[-nu[k_] for k_ in range(4, 8)] for nu in nus])                      # U = kernel of the three functionals in V_7
    U = [[Z0]+[s[i][j] for i in range(3)]+[iv(int(j == l)) for l in range(4)] for j in range(4)]
    F.update(d=d, k=k, a=a, n7=n7, lam=lam, y=y, be=be, ze=ze, live=live, nus=nus, U=U, q=q, F5=F5, u4=mul(lin(k), qq), kd=kd, z=z, e=(e1, e2), f6=f6, Q=Q, E0=lam[0]*lam[2]-lam[1]*lam[1]); return F
# ---------- right half: what does not depend on the hidden parameters ----------
def right_functionals(c, D_, X, om1, F):
    e = (D_+1)*(-12); c2 = c*c; v0 = [Z0, ONE, Z0, e/(c2*6), -e/(c2*c*6), e/(c2*c2*20)]; om = J(v0); g = D_*(D_+1)*12/c2; n11 = comb((ONE, der(c, 3)), (D_, der0(3)), (g, der0(1)))
    ga = [Z0]+[sum((n11[j+1]*WM[i][j] for j in range(7)), Z0) for i in range(7)]                              # B(s^i, ga) = nu_11(s^i), i = 1..7
    H = [u for j, u in enumerate(F['U']) if j != PICK['ga']-4]; Jo, so = J(om), mul(lin(X), om)
    Elin = [ap(nu, ga) for nu in F['nus']]+[pair(Jo, h) for h in H]+[pair(so, h) for h in H]
    a = [pair(om, h) for h in H]; p = PICK['om']; N = [comb((a[p], H[i]), (-a[i], H[p])) for i in range(3) if i != p]
    A = [[pair([Z0]*k+v0, h) for h in N] for k in range(3)]; br = lambda i, j: A[i][0]*A[j][1]-A[i][1]*A[j][0]; b01, b02, b12 = br(0, 1), br(0, 2), br(1, 2)
    Eq = (b01*om1-b02)*om1+b12; om2 = b02/b01-om1; hs = []
    for o in (om1, om2): u = [A[1][i]-o*A[0][i] for i in (0, 1)]; hs.append(comb((u[1], N[0]), (-u[0], N[1])))
    hs.append(H[p]); nus = [[pair([Z0]*k+[ONE], h) for k in range(8)] for h in hs]
    return dict(c=c, D=D_, X=X, e=e, v0=v0, om=om, g=g, n11=n11, ga=ga, H=H, Elin=Elin, Eq=Eq, om12=(om1, om2), b01=b01, aom=a, hs=hs, nus=nus)
# ---------- Lemma A ----------
class Half:
    """c: nodes; A: rows of the tableau (if withA); rows: (order, row, functional)"""
    def __init__(s, c, A, rows, withA): s.c, s.A, s.rows, s.withA, s.zeta = c, A, rows, withA, []
    def add(s, j, x, nu, tau=None, skip=0):
        n = len(s.c); use = [r for r in s.rows[:len(s.rows)-skip] if r[0] >= j-1]; m = len(use); assert m <= j, (m, j)
        def combination(targets):
            """coefficients from the values on 1, ..., t^(m-1); the combination exists (CHECK.md), so these are the coefficients"""
            S = solve([[r[2][k] for r in use] for k in range(m)], [[t[k] for t in targets] for k in range(m)]); return [[sum((S[l][q]*use[l][1][i] for l in range(m)), Z0) for i in range(n)] for q in range(len(targets))]
        ts = [nu[k+1]-x*nu[k] for k in range(j)]; tg = [nu[k+1]*Fr(1, k+1) for k in range(j)]; gr = None
        if tau is None:
            out = combination([ts, tg] if s.withA else [ts]); sig = out[0]; gr = out[1] if s.withA else None
            tau = [Z0 if exact0(v) else v/(x-ci) for v, ci in zip(sig, s.c)]
        else:
            tau = [tau.get(i, Z0) for i in range(n)]
            if s.withA: gr = combination([tg])[0]
        zeta = nu[0]+sum(tau, Z0); s.zeta.append(zeta)
        if s.withA: s.A.append([(gr[i]+sum((tau[k]*s.A[k][i] for k in range(i+1, n)), Z0))/zeta for i in range(n)])
        s.c.append(x); s.rows = [(o, r+[Z0], f) for o, r, f in s.rows]+[(j, [-t for t in tau]+[zeta], nu)]
    def mix45(s, th):
        """stage 5 := (1-th) stage 5 + th stage 4 (same node): A -> S A S^-1, rows r -> r S^-1"""
        u = 1/(1-th); col = lambda r: r[:3]+[r[3]-th*u*r[4], u*r[4]]+r[5:]; s.rows = [(o, col(r), f) for o, r, f in s.rows]
        if s.withA:
            A = s.A; new4 = list(A[3]); new5 = [(1-th)*p+th*q for p, q in zip(A[4][:3], A[3])]+[(1-th)*A[4][3]]; s.A = A[:3]+[new4, new5]+[col(r) for r in A[5:]]
def nu6(a, x): return comb((ONE, der(a, 1)), ((a-x)/x, der0(1)))
def partner(c, D_, x): return c*(c-x)/(c-(1+D_)*x)
def right_half(R, r2, r3, x6, x8, x10, th, withA):
    c, D_, g = R['c'], R['D'], R['g']; k = 6*r2*r3-4*(r2+r3)+3; one = ONE
    b2 = (2*r3-1)/(12*r2*(r3-r2)*(1-r2)); b3 = (1-2*r2)/(12*r3*(r3-r2)*(1-r3)); b4 = k/(12*(1-r2)*(1-r3)); A = None
    if withA:
        a32 = r3*(r3-r2)/(2*r2*(1-2*r2)); a42 = (1-r2)*(r2+r3-1-(2*r3-1)*(2*r3-1))/(2*r2*(r3-r2)*k); a43 = (1-2*r2)*(1-r2)*(1-r3)/(r3*(r3-r2)*k)
        A = [[], [r2*c], [(r3-a32)*c, a32*c], [(1-a42-a43)*c, a42*c, a43*c], [(1-b2-b3-b4)*c, b2*c, b3*c, b4*c]]
    W = [(1-b2-b3-b4)*c, b2*c, b3*c, b4*c, Z0]
    H = Half([Z0, r2*c, r3*c, c, c], A, [(99, [one]+[Z0]*4, [one]+[Z0]*7), (4, [Z0]*4+[one], E_(c)), (3, W, I_(c))], withA); H.k = k
    x7, x9, x11 = (partner(c, D_, x) for x in (x6, x8, x10)); d1, d2, d3 = (der(c, i) for i in (1, 2, 3)); o1, o2, o3 = (der0(i) for i in (1, 2, 3))
    H.add(4, x6, nu6(c, x6)); H.add(5, x7, comb((one, d1), (D_, o1))); H.add(5, x8, comb((c-x9, d2), (-x9*D_, o2))); H.add(6, x9, comb((one, d2), (D_, o2)))
    H.add(6, x10, comb((c-x11, d3), (-x11*D_, o3), (-x11*g, o1))); H.add(7, x11, R['n11']); n = R['nus']
    H.add(7, R['om12'][0], n[0]); H.add(7, R['om12'][1], n[1], skip=1); H.add(7, R['X'], n[2]); H.mix45(th); return H
def left_half(F, r, change=0):
    """r = c_2/c_4.  Stages 1..14; theta_L from r_11 n^2 = 0, n = A e_2 (change: only for a control)"""
    d, k, x, y, w = (F[q] for q in 'dkxyw'); one = ONE; c2 = r*d
    A = [[], [c2], [d*Fr(1, 2)-d/(8*r), d/(8*r)], [d/(2*r)-d, -d/(2*r), 2*d], [d*Fr(1, 6), Z0, d*Fr(2, 3), d*Fr(1, 6)]]
    L = Half([Z0, c2, d*Fr(1, 2), d, d], A, [(99, [one]+[Z0]*4, [one]+[Z0]*7), (4, [Z0]*4+[one], E_(d)), (3, A[4]+[Z0], I_(d))], True)
    L.add(4, k, nu6(d, k)); L.add(5, k, F['n7'], {4: F['a']}); L.add(5, x, I_(x)); L.add(6, x, E_(x), {}); L.add(6, y, E_(y), {}); L.add(6, w, F['ze'])
    for nu, (n, p, q) in zip(F['nus'], F['live']): L.add(7, n, nu, {8: p, 9: q})
    r11 = next(v for o, v, f in L.rows if f is F['ze']); assert all(exact0(v) for v in r11[11:]); n = [Z0, Z0]+[L.A[i][1] for i in range(2, 14)]; assert exact0(n[4])
    old = dot(r11, [v*v for v in n]); L.r11_5, L.n4 = r11[4], n[3]; L.thL = old/(r11[4]*n[3]*n[3])+change; L.mix45(L.thL); return L
# ---------- join ----------
ZL = (1, 2, 3, 4, 5, 6, 7, 10); WL = (0, 8, 9, 11, 12, 13)                     # Z = {2..8, 11}, W = {1, 9, 10, 12, 13, 14}
def join(F, RH):
    R7 = [(r, f) for o, r, f in RH.rows if o >= 6]; assert len(R7) == 7 and len(RH.c) == 14; N = range(14)
    inv = solve([[f[k] for k in range(7)] for r, f in R7], [[r[i] for i in N] for r, f in R7]); f = [[inv[k][i] for k in range(7)] for i in N]       # functional_k(f_i) = (R_k)_i
    y = [1-h for h in RH.c]; cW = [Z0, F['x'], F['y']]+[l[0] for l in F['live']]; pW = [pw(c, 5) for c in cW]; V = [[p[k] for p in pW] for k in range(6)]
    mom = [[pair(f[i], [Z0]*k+[ONE]) for k in range(8)] for i in N]
    S = solve(V, [[mom[i][k+1]-y[i]*mom[i][k] for i in N]+[Fr(1, k+1)-sum((mom[i][k] for i in N), Z0)] for k in range(6)])
    rho = [[S[a][i]/(cW[a]-y[i]) for a in range(6)] for i in N]; b1 = [S[a][14]+sum((rho[i][a] for i in N), Z0) for a in range(6)]; eta = [mom[i][0]-sum(rho[i], Z0) for i in N]
    t = [[Z0, ONE, Z0]+[l[1] for l in F['live']], [Z0, Z0, ONE]+[l[2] for l in F['live']]]; tr = [[-dot(rho[i], v) for i in N] for v in t]
    Sab = [sum((b1[a]*t[p][a]*t[q][a] for a in range(6)), Z0)+sum((tr[p][i]*tr[q][i]/eta[i] for i in N), Z0) for p, q in ((0, 0), (0, 1), (1, 1))]
    return dict(f=f, y=y, cW=cW, V=V, mom=mom, rho=rho, b1=b1, eta=eta, t=t, tr=tr, S=Sab)
NAMES = 'xi x w al w3 w4 a4 c D X om1 r2 x8/c x10/c'.split()
EQS = ['E0 (opening)', "nu_12(ga)", "nu_13(ga)", "nu_14(ga)"]+['B(J om,h%d)' % i for i in (1, 2, 3)]+['B((s-X)om,h%d)' % i for i in (1, 2, 3)]+['quadratic for om1', 'S_11', 'S_12', 'S_22']
def parts(v, fixed, withA=False):
    xi, x, w, al, w3, w4, a4, c, D_, X, om1, r2, q8, q10 = v; F = left_functionals(xi, x, w, al, w3, w4, a4); R = right_functionals(c, D_, X, om1, F)
    RH = right_half(R, r2, iv(fixed['r3']), c*fixed['x6/c'], q8*c, q10*c, iv(fixed['theta']), withA); return F, R, RH, join(F, RH)
def system(v, fixed): F, R, RH, S = parts(v, fixed); return [F['E0']]+R['Elin']+[R['Eq']]+S['S']
