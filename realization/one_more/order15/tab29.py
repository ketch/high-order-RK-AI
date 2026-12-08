"""Tableau with 29 stages from the functionals of core.py (Lemma A, join).  Any arithmetic of core.py."""
import core
from core import *
TOL = [1e-5]                                                                 # threshold for "equal nodes"
class Half:
    def __init__(s): s.c = [0*core.ONE]; s.A = [[]]; s.ann = [(99, [core.ONE], [core.ONE]+[0*core.ONE]*TOP)]; s.bad = []
    def comb(s, k, target):
        """combination of the rows of order >= k with functional `target` on P_k"""
        R = [r for r in s.ann if r[0] >= k]; n = len(s.c); M = [[r[2][i] for r in R] for i in range(k+1)]
        x = consistent(M, [target[i] for i in range(k+1)]); return [sum((x[l]*R[l][1][i] for l in range(len(R))), 0*core.ONE) for i in range(n)]
    def add(s, k, x, nu, skip=()):
        n = len(s.c); sig = s.comb(k-1, [nu[i+1]-x*nu[i] for i in range(k)]); g = s.comb(k-1, [nu[i+1]/(i+1) for i in range(k)]); m = max(map(size, sig)) or 1; tau = []
        for i in range(n):
            if size(x-s.c[i]) < TOL[0]: s.bad.append((n+1, i+1, size(sig[i])/m)); tau.append(0*core.ONE)
            else: tau.append(sig[i]/(x-s.c[i]))
        ze = nu[0]+sum(tau, 0*core.ONE); s.A.append([(g[i]+sum((tau[j]*s.A[j][i] for j in range(i+1, n)), 0*core.ONE))/ze for i in range(n)]); s.c.append(x)
        s.ann = [(o, r+[0*core.ONE], f) for o, r, f in s.ann]+[(k, [-t for t in tau]+[ze], list(nu))]
def opening(L, x, r):
    """stages 1..8: order 6 at stage 8 (7-stage method of order 6, dim F_4 = 4); r = c2, c3, c5, c6 divided by x"""
    one = core.ONE; r2, r3, r5, r6 = r; I2 = [BE_(j) for j in range(6)]; s = solve([[I2[1], I2[2]], [I2[2], I2[3]]], [[-I2[3]], [-I2[4]]]); q, p = s[0][0], s[1][0]; u = [0*one, q, p, one]
    c2, c3, c5, c6 = r2*x, r3*x, r5*x, r6*x; X = pw(x, TOP+2); u = [u[j]*X[3-j] for j in range(4)]; L.add(1, c2, E_(c2)); L.add(2, c3, E_(c3))
    q3 = [0*one, -c3, one]; N4 = functional([J(q3), u], {1: one}, 3); c4 = ap(N4, [0*one]+q3)/ap(N4, q3); L.add(3, c4, N4); L.add(3, c5, functional([u], {1: 0*one, 2: one}, 3))
    L.add(4, c6, [X[k+2]/((k+1)*(k+2)) for k in range(TOP+1)]); L.add(5, x, I_(x)); L.add(6, x, E_(x))
def BE_(j): return core.BE[1][j]                                             # int (1-t) t^j
def left_half(F, r):
    L = Half(); x, g = F['x'], F['g']; one = core.ONE; opening(L, x, r); c9 = x/(1-g); L.add(5, c9, lin((one, der(x, 1)), (g, der0(1)))); L.add(6, c9, F['ze']); L.add(6, F['y'], E_(F['y']))
    for nu, (w, a, b) in zip(F['nus'], F['live'][2:]): L.add(7, w, nu)
    n = len(L.c); e2 = [0*one]*n; e2[1] = one; nc = [sum((L.A[i][j]*e2[j] for j in range(i)), 0*one) for i in range(n)]; z = L.ann[10-1-0]; L.n = nc
    ze = [r for r in L.ann if r[0] == 6 and len([1 for v in r[1][10:] if size(v) > 0]) == 0 and size(r[1][9]) > 0][0]; L.zn2 = sum((ze[1][i]*nc[i]*nc[i] for i in range(n)), 0*one); L.zrow = ze[1]
    return L
def right_half(R0, L0, hid):
    """hid = r2, r3, h6, h9, h11 (theta later); h6, h9, h11 are nodes"""
    r2, r3, h6, h9, h11 = hid; C = R0['C']; one = core.ONE; R = Half(); al, be = r2, r3; g = 6*al*be-4*(al+be)+3; z = 0*one
    a32 = be*(be-al)/(2*al*(1-2*al)); a42 = (1-al)*(al+be-1-(2*be-1)*(2*be-1))/(2*al*(be-al)*g); a43 = (1-2*al)*(1-al)*(1-be)/(be*(be-al)*g)
    b2 = (2*be-1)/(12*al*(be-al)*(1-al)); b3 = (1-2*al)/(12*be*(be-al)*(1-be)); b4 = g/(12*(1-al)*(1-be))
    R.c = [z, al*C, be*C, C*one, C*one]; R.A = [[], [al*C], [(be-a32)*C, a32*C], [(1-a42-a43)*C, a42*C, a43*C], [(1-b2-b3-b4)*C, b2*C, b3*C, b4*C]]
    R.ann = [(99, [one, z, z, z, z], [one]+[z]*TOP), (4, [z]*4+[one], E_(C)), (3, R.A[4]+[z], I_(C))]; pc = pw(C, TOP); U = lambda nu: [a*b for a, b in zip(nu, pc)]+[z]*(TOP+1-len(nu))   # functional in s/C -> in s
    f, r, Jf = R0['f1'], R0['r1'], R0['Jf1']; d1, d2, o1, o2 = der(one, 1), der(one, 2), der0(1), der0(2); de = -ap(d1, f); zz = -de*2*f[2]; H6, H9, H11 = h6/C, h9/C, h11/C
    part = lambda h: (1-h)/(1-(1+de)*h); H7, H8 = part(H6), part(H9)
    n7 = lin((one, d1), (de, o1)); n9 = lin((one, d2), (de, o2), (zz, o1)); add = lambda o, h, nu: R.add(o, h*C, U(nu))
    add(4, H6, lin((one, d1), ((1-H6)/H6, o1))); add(5, H7, n7); add(5, H8, lin((1-H9, d2), (-H9*de, o2), (-H9*zz, o1))); add(6, H9, n9)
    q = [z, z, one, -2*one, one]; Jq = J(q); JJq = J(Jq); n10 = functional([Jf, JJq, f, [z]+f], {6: one, 1: z}, 6); H10 = ap(n10, [z]+Jq)/ap(n10, Jq); add(6, H10, n10)
    n11 = functional([Jf, sh(f, H11), r], {1: one, 2: z, 3: z}, 6); add(6, H11, n11); n12 = R0['n12s']; h = sh(f, H11); H12 = ap(n12, [z]+h)/ap(n12, h); add(7, H12, n12)
    g, H, P0, j, t = joinmats(L0, R0); row = lambda u, M: [u[0]*M[0][k]+u[1]*M[1][k] for k in (0, 1)]; u14 = [one, 2*one]; u13 = row(u14, j); P0T = [[P0[0][0], P0[1][0]], [P0[0][1], P0[1][1]]]; k = 0 if size(u13[0]) >= size(u13[1]) else 1
    x13 = row(u13, t)[k]/u13[k]; x14 = t[0][0]+t[1][1]-x13
    for u, node in ((u13, x13), (u14, x14)):
        s = [a[0] for a in solve(P0T, [[a] for a in u])]; R.add(7, node, [s[0]*pair(mon(k), H[0])+s[1]*pair(mon(k), H[1]) for k in range(TOP+1)])
    return R
def join(L, R, F, th=None, pos=(7, 10, 11, 12, 13, 14)):
    one = core.ONE; nl, nr = len(L.c), len(R.c); rr = [r for r in R.ann if r[0] >= 6]; assert len(rr) == 7; Mi = solve([[r[2][k] for k in range(7)] for r in rr], [[one if i == j else 0*one for j in range(7)] for i in range(7)])
    RA = [row+[0*one]*(nr-len(row)) for row in R.A]; rows = [r[1] for r in rr]
    if th is not None:                                                       # stage 5 := (1-th) stage 5 + th stage 4
        u = one/(1-th); col = lambda r: r[:3]+[r[3]-th*u*r[4], u*r[4]]+r[5:]; A = [col(r) for r in RA]; A[4] = [(1-th)*p+th*q for p, q in zip(A[4], A[3])]; A[4][4] = A[4][3]*0 if False else A[4][4]*0; A[3][3] = A[3][4] = 0*one; RA = A; rows = [col(r) for r in rows]
    f = [[sum((Mi[k][l]*rows[l][i] for l in range(7)), 0*one) for k in range(7)] for i in range(nr)]; y = [1-h for h in R.c]
    A2 = [[RA[nr-1-j][nr-1-i] if nr-1-i < nr-1-j else 0*one for j in range(nr)] for i in range(nr)]; f = f[::-1]; y = y[::-1]; m = [[pair(f[i], mon(k)) for k in range(9)] for i in range(nr)]
    rho = []; a21 = []
    for i in range(nr): g = L.comb(7, [m[i][k+1]-y[i]*m[i][k] for k in range(8)]); rho.append([g[j]/(L.c[j]-y[i]) if size(g[j]) else 0*one for j in range(nl)])
    for i in range(nr):
        la = L.comb(7, [m[i][k+1]/(k+1)-sum((A2[i][j]*m[j][k] for j in range(i)), 0*one) for k in range(8)])
        a21.append([la[j]+sum((A2[i][l]*rho[l][j] for l in range(i)), 0*one)-sum((rho[i][l]*L.A[l][j] for l in range(j+1, nl)), 0*one) for j in range(nl)])
    eta = [one]*nl+[m[i][0]-sum(rho[i], 0*one) for i in range(nr)]; b = L.comb(7, [one/(k+1)-sum((m[i][k] for i in range(nr)), 0*one) for k in range(8)]); b = [b[j]+sum((rho[i][j] for i in range(nr)), 0*one) for j in range(nl)]+[one]*nr
    n = nl+nr; A = [[0*one]*n for _ in range(n)]
    for i in range(nl):
        for j in range(i): A[i][j] = L.A[i][j]
    for i in range(nr):
        A[nl+i][:nl] = a21[i]
        for j in range(i): A[nl+i][nl+j] = A2[i][j]
    tl = [[0*one]*nl, [0*one]*nl]
    for k, (w, p, q) in zip(pos, F['live']): tl[0][k] = p; tl[1][k] = q
    t = [tv+[-sum((rho[i][j]*tv[j] for j in range(nl)), 0*one) for i in range(nr)] for tv in tl]
    S = [sum((b[j]*t[a][j]*t[c][j]/eta[j] for j in range(n)), 0*one) for a, c in ((0, 0), (0, 1), (1, 1))]
    return dict(A=A, b=b, c=L.c+y, eta=eta, t=t, S=S)
def scaled(T):
    n = len(T['b']); e = T['eta']; return [[T['A'][i][j]*e[j]/e[i] for j in range(n)] for i in range(n)], [T['b'][i]*e[i] for i in range(n)], T['c']
def build(z, hidL, hidR, th=None):
    F = left_fun(z[:8]); R0 = right_fun(z[8:14]); L = left_half(F, hidL); R = right_half(R0, F, hidR); return F, L, R, join(L, R, F, th)
