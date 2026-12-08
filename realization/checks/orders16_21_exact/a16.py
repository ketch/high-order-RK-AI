"""Claim (A): order 16 with 31 stages. Own program, other equations than cgpt/priority-work (CHECK.md, Section 3).
Visible system: 19 unknowns, no elimination of k, y, be, b4, no polynomial of degree 14, no determinant; L = <P0, t P0, T1, T2> (Lagrange form).
Hidden system: S_pq = D_pq = 0, T_p = 0 (value of t_p at stage 31) from the three rows R^P0, R^T1, R^T2; no moments, no rho.
usage: a16.py METHODFILE OUT.pkl BITS"""
import sys, pickle
from ball import *
F = lambda a, b=1: R(Fraction(a)/b)
# ---------- stage systems (Lemma A of order15_28/CHECK.md) ----------
class Sys:
    def __init__(s, c, A, rows): s.c, s.A, s.rows, s.zeta = list(c), A, rows, []          # rows: [order, functional, row]
    def add(s, j, x, nu, tau=None):
        use = [r for r in s.rows if r[0] >= j-1]; m = len(use); n = len(s.c); M = [[r[1][k] for r in use] for k in range(m)]
        want = [[nu[k+1]-x*nu[k], nu[k+1]*F(1, k+1)] for k in range(m)]; sol = solve(M, want)
        comb_ = lambda q: [dot([sol[l][q] for l in range(m)], [use[l][2][i] for l in range(m)]) for i in range(n)]
        if tau is None:
            sg = comb_(0); tau = []
            for v, ci in zip(sg, s.c): tau.append(v/(x-ci))
        else: tau = [tau.get(i, R(0)) for i in range(n)]
        z = nu[0]+dot([R(1)]*n, tau); chk(z); s.zeta.append(z)
        if s.A is not None:
            g = comb_(1); s.A.append([(g[i]+dot(tau[i+1:], [s.A[k][i] for k in range(i+1, n)]))/z for i in range(n)])
        s.c.append(x); s.rows = [[o, f, r+[R(0)]] for o, f, r in s.rows]+[[j, nu, [-t for t in tau]+[z]]]
    def mix(s, th):
        """new stage 5 = (1-th) stage 5 + th stage 4"""
        u = 1/(1-th); col = lambda r: r[:3]+[r[3]-th*u*r[4], u*r[4]]+r[5:]; s.rows = [[o, f, col(r)] for o, f, r in s.rows]
        if s.A is not None:
            a4, a5 = s.A[3], s.A[4]; s.A = s.A[:4]+[[(1-th)*a5[i]+th*a4[i] for i in range(3)]+[(1-th)*a5[3]]]+[col(r) for r in s.A[5:]]
def delta(x, n): return pows(x, n)
def I_(x, n): p = pows(x, n+1); return [p[k+1]*F(1, k+1) for k in range(n+1)]
def dr(x, i, n): p = pows(x, n); return [p[k-i]*(factorial(k)//factorial(k-i)) if k >= i else R(0) for k in range(n+1)]
# ---------- visible system ----------
VN = 'd x k y w al be w3 a3 b3 w4 a4 b4 c D X e1 e2 tp'.split()
def om_(Dd): v0 = [R(0), R(1), R(0), (Dd+1)*(-2), (Dd+1)*2, (Dd+1)*F(-3, 5)]; return v0, J(v0)                     # variable z = s/c
def unscale(f, c): p = pows(1/c, len(f)-1); return [a*b for a, b in zip(f, p)]                                      # f(s/c) as polynomial in s
def leftL(x, y, live):
    """P0, tP0, T1, T2"""
    nodes = [R(0), x, y]+[l[0] for l in live]; P0 = prod(*[lin(n) for n in nodes]); lag = []
    for i, n in enumerate(nodes): q = prod(*[lin(m) for k, m in enumerate(nodes) if k != i]); e = 1/ev(q, n); lag.append([a*e for a in q])
    t1 = [R(0), R(1), R(0)]+[l[1] for l in live]; t2 = [R(0), R(0), R(1)]+[l[2] for l in live]
    return nodes, [P0, shift(P0), comb(*zip(t1, lag)), comb(*zip(t2, lag))], (t1, t2)
def leftpolys(d, x, k, y, w, al, be, w3):
    q = [R(0), -d, R(1)]; qq = mul(q, dif(q)); q2 = mul(q, q); a = ev(J(q2), k)/ev(J(q2), d); Q = prod([R(0), R(1)], [R(0), R(1)], lin(x), lin(x))
    n7 = lambda f: ev(f, k)-a*ev(f, d); lam = [n7(dif(shift(Q, i))) for i in range(3)]; F5 = prod(Q, lin(y), lin(y))
    ze = lambda f: ev(J(f), w)-al*ev(J(f), x)-be*ev(J(f), y); base = prod([R(0), R(1)], lin(x), lin(y), lin(w)); z = [ze(shift(base, i)) for i in range(3)]
    # kernel of ze on base*P_2, basis with coefficient 1 at t^2 resp. t (divisor z[0])
    g1 = mul(base, [-z[1]/z[0], R(1)]); g2 = mul(base, [-z[2]/z[0], R(0), R(1)]); f6 = comb((ev(g2, w3), g1), (-ev(g1, w3), g2))
    return q, qq, q2, a, lam, F5, ze, g1, g2, f6
def visible(v):
    d, x, k, y, w, al, be, w3, a3, b3, w4, a4, b4, c, Dd, X, e1, e2, tp = v
    q, qq, q2, a, lam, F5, ze, g1, g2, f6 = leftpolys(d, x, k, y, w, al, be, w3)
    eq = [ev(J(J(mul(lin(k), qq))), x), lam[1]-y*lam[0], lam[2]-y*lam[1], ze(dif(F5))*0+ev(J(F5), w)-al*ev(J(F5), x)-be*ev(J(F5), y)]
    eq += [ev(J(g), w3)-a3*ev(J(g), x)-b3*ev(J(g), y) for g in (g1, g2)]+[ev(J(f6), w4)-a4*ev(J(f6), x)-b4*ev(J(f6), y)]
    L = leftL(x, y, [(w, al, be), (w3, a3, b3), (w4, a4, b4)])[1]; v0, om = om_(Dd); u = J(om)
    f1, f2, f3 = J(u), comb((R(1), shift(u)), (-X/c, u)), comb((R(1), shift(om, 2)), (-e1, shift(om)), (e2, om), (-tp, u))
    return eq+[B(unscale(f, c), h) for f in (f1, f2, f3) for h in L]
# ---------- right half ----------
def visdata(V):
    """everything about the right rows of order 8 that does not depend on the hidden parameters (variable z)"""
    d, x, k, y, w, al, be, w3, a3, b3, w4, a4, b4, c, Dd, X, e1, e2, tp = V
    nodes, L, t = leftL(x, y, [(w, al, be), (w3, a3, b3), (w4, a4, b4)]); v0, om = om_(Dd); u = J(om); disc = e1*e1-4*e2; assert disc > 0; r = disc.sqrt(); a, h = (e1+r)/2, (e1-r)/2
    M = [[B(unscale(f, c), l) for l in L] for f in (om, shift(om), u)]
    fu = [[B([R(0)]*j+[R(1)], l)/p for j, p in enumerate(pows(c, 8))] for l in L]                                  # values of B(.,l) on z^j
    # coordinates (in L) of h14, h15, h16, h17: M x = (0,0,0), (1,a,0), (1,h,0), (0,0,1), normalized by one coordinate
    for pick in range(4):
        try: S = solve([[row[j] for j in range(4) if j != pick] for row in M], [[-row[pick], i0, i1, i2] for row, i0, i1, i2 in zip(M, (1, a, 0), (1, h, 0), (0, 0, 1))]); break
        except ZeroDivisionError: continue
    H = []
    for q in range(4): cc = [S[i][q] for i in range(3)]; cc.insert(pick, R(int(q == 0))); H.append(cc)
    return dict(c=c, D=Dd, X=X, a=a, h=h, v0=v0, om=om, u=u, L=L, t=t, nodes=nodes, H=H, Hinv=solve([list(r) for r in H], [[int(i == j) for j in range(4)] for i in range(4)]), fun=[[dot(cc, [f[j] for f in fu]) for j in range(9)] for cc in H],
        TT=[[[B([R(1)], shift(mul(L[2+p], L[2+q]), e)) for q in range(2)] for p in range(2)] for e in range(2)], disc=disc)
def right(G, hid, withA):
    r2, r3, x6, x8, x10, th, w1, w2 = hid; Dd = G['D']; N = 8; one = R(1)
    # classical order 4: weights from the moments, then a32 from order 3, a42, a43 from order 4
    bb = solve([[one, one, one], [r2, r3, one], [r2*r2, r3*r3, one]], [[F(1, 2)], [F(1, 3)], [F(1, 4)]])              # b_i c_i, i = 2, 3, 4
    b2, b3, b4 = bb[0][0]/r2, bb[1][0]/r3, bb[2][0]; b1 = 1-b2-b3-b4; A = None
    if withA:
        # b A = b(1-c) (true for every explicit method of order 4 with 4 stages)
        a43 = b3*(1-r3)/b4; a32 = F(1, 24)/(b4*a43*r2); a42 = (b2*(1-r2)-b3*a32)/b4; A = [[], [r2], [r3-a32, a32], [1-a42-a43, a42, a43], [b1, b2, b3, b4]]
    z = R(0); S = Sys([z, r2, r3, one, one], A, [[99, [one]+[z]*N, [one]+[z]*4], [4, [one]*(N+1), [z]*4+[one]], [3, I_(one, N), [b1, b2, b3, b4, z]]])
    d1, d2, d3 = (dr(one, i, N) for i in (1, 2, 3)); o1, o2, o3 = (dr(z, i, N) for i in (1, 2, 3)); g = 12*Dd*(Dd+1); part = lambda x: (1-x)/(1-(1+Dd)*x); x7, x9, x11 = map(part, (x6, x8, x10))
    S.add(4, x6, comb((one, d1), ((1-x6)/x6, o1))); S.add(5, x7, comb((one, d1), (Dd, o1))); S.add(5, x8, comb((1-x9, d2), (-x9*Dd, o2))); S.add(6, x9, comb((one, d2), (Dd, o2)))
    n11 = comb((one, d3), (Dd, o3), (g, o1)); S.add(6, x10, comb((1-x11, d3), (-x11*Dd, o3), (-x11*g, o1))); S.add(7, x11, n11)
    v0, om, u = G['v0'], G['om'], G['u']; pol = [om, shift(om), u, v0, shift(v0), shift(v0, 2), [R(0), R(0), R(0), R(1)]]                # last condition: normalization modulo n11
    for w in (w1, w2):
        s = solve([[(p[j] if j < len(p) else R(0)) for j in range(1, 8)] for p in pol], [[t] for t in (0, 0, 0, 1, w, w*w, 0)]); S.add(7, w, [R(0)]+[q[0] for q in s]+[R(0)])
    yy = prod(v0, lin(w1), lin(w2)); f14 = G['fun'][0]; p0 = ap(f14, shift(yy))/ap(f14, yy)
    for x, f in zip((p0, G['a'], G['h'], G['X']/G['c']), G['fun']): S.add(8, x, f)
    S.mix(th); return S
def hidden_eq(G, hid):
    S = right(G, hid, False); rows = [r for o, f, r in S.rows if o == 8]; n = len(S.c); assert len(rows) == 4 and n == 17
    # h_k = sum_l H[k][l] L_l, so R^(L_l) = sum_k Hinv[l][k] R_k
    RL = [[dot(G['Hinv'][l], [r[i] for r in rows]) for i in range(n)] for l in (0, 2, 3)]; W, U = RL[0], RL[1:]; y = [1-G['c']*z for z in S.c]; T = G['L'][2:]
    eta = [W[i]/ev(G['L'][0], y[i]) for i in range(n)]; out = []
    for e in (0, 1):
        for p, q in ((0, 0), (0, 1), (1, 1)): out.append(dot([U[p][i]*U[q][i]*(y[i] if e else 1) for i in range(n)], [1/eta[i] for i in range(n)])-G['TT'][e][p][q])
    return out+[U[p][0]/eta[0]-ev(T[p], R(1)) for p in (0, 1)], S, eta, U, y
def start(path):
    v = [F(s) for s in open(path).read().splitlines()[1].split(' = ')[1].split()]; v = list(map(R, v)); x, w, al, w3, w4, a4, c, Dd, X = v[:9]
    # xi: root of lam0 lam2 = lam1^2 near 1.02538 (only a start value); the eliminated quantities from their linear equations
    def lam(xi):
        d = x/xi; q = [R(0), -d, R(1)]; qq = mul(q, dif(q)); k = ev(J(J(shift(qq))), x)/ev(J(J(qq)), x); return d, k, leftpolys(d, x, k, x/2, w, al, al, w3)[4]
    f = lambda xi: (lambda l: l[2][0]*l[2][2]-l[2][1]*l[2][1])(lam(xi)); s0, s1 = R('1.02538122293959'), R('1.02538122293958'); f0, f1 = f(s0), f(s1)
    for _ in range(9): s2 = (s1-f1*(s1-s0)/(f1-f0)).mid(); s0, f0, s1, f1 = s1, f1, s2, f(s2).mid()
    d, k, l = lam(s1); y = l[1]/l[0]; p = leftpolys(d, x, k, y, w, al, R(0), w3); F5 = J(p[5]); be = (ev(F5, w)-al*ev(F5, x))/ev(F5, y); p = leftpolys(d, x, k, y, w, al, be, w3); g1, g2, f6 = map(J, p[7:])
    s = solve([[ev(g1, x), ev(g1, y)], [ev(g2, x), ev(g2, y)]], [[ev(g1, w3)], [ev(g2, w3)]]); a3, b3 = s[0][0], s[1][0]; b4 = (ev(f6, w4)-a4*ev(f6, x))/ev(f6, y)
    L = leftL(x, y, [(w, al, be), (w3, a3, b3), (w4, a4, b4)])[1]; v0, om = om_(Dd); M = [[B(unscale(f, c), h) for f in (shift(om), om, J(om))]+[B(unscale(shift(om, 2), c), h)] for h in L[:3]]
    s = solve([r[:3] for r in M], [[r[3]] for r in M]); return list(map(mid, [d, x, k, y, w, al, be, w3, a3, b3, w4, a4, b4, c, Dd, X, s[0][0], -s[1][0], s[2][0]])), v[9:]
if __name__ == '__main__':
    setprec(int(sys.argv[3])); v, hid = start(sys.argv[1]); print('visible system, max abs at the start:', max(abs(a) for a in visible(v)).str(3, radius=False)); P = print
    v = newton(visible, v, 4); krawczyk(visible, v, '1e-60'); V = krawczyk(visible, v, '1e-390')
    for n, a in zip(VN, V): print('     %-3s %s' % (n, a.str(40)))
    G = visdata(V); print('   discriminant e1^2-4e2 =', G['disc'].str(20)); Gm = visdata([mid(a) for a in V]); h = newton(lambda q: hidden_eq(Gm, q)[0], hid, 4)
    eq = lambda q: hidden_eq(G, q)[0]; krawczyk(eq, h, '1e-70'); H = krawczyk(eq, h, '1e-330')
    for n, a, b in zip("r2 r3 x6 x8 x10 th w' w''".split(), H, hid): print('     %-3s %s   minus stored: %s' % (n, a.str(40), abs(a-b).str(3, radius=False)))
    pickle.dump(([(str(a.mid().str(700, radius=False)), str(a.rad().str(5, radius=False))) for a in V+H]), open(sys.argv[2], 'wb'))
