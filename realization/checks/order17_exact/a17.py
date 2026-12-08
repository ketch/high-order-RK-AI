"""Order 17 with 35 stages: own equations (CHECK.md, Section 5), own ball arithmetic.
Visible system: 65 equations in 66 unknowns, one unknown fixed. Nothing is eliminated: the kernels U_7 are replaced by multipliers, there are no interpolating
polynomials and no determinant. Hidden system: eight equations from the four right rows of order 8 only; no moments, no rho, no left weights.
usage: a17.py METHODFILE OUT.pkl [name of the fixed unknown]"""
import sys, pickle
from fixball import *
Fr = Fraction; q_ = lambda a, b=1: R(Fr(a, b))
VN = ['xi', 'z1', 'w1', 'w3', 'k', 'm', 't1', 'w2', 't2', 'm1', 't3', 'm2', 'm3']          # nodes in the unit d
for j_ in range(4): VN += ['y%d' % (15+j_)]+['P%d,%d' % (15+j_, i) for i in range(3)]+['M%d,%d' % (15+j_, i) for i in range(3+j_)]
VN += ['d', 'c', 'D', 'X', 'e1', 'e2', 'tp']+['mu%d,%d' % (i, j) for i in range(3) for j in range(4)]
assert len(VN) == 66
def unpack(v): return dict(zip(VN, v))
def opening(g):
    """B_5 after stage 9 = <g1,g2>; kernel K6 in P_6 of the rows of order 6 after stage 10 = <Jg1,Jg2,(t-z1)g1,(t-z1)g2>; ps in both; B_6 = <f1,f2,f3>"""
    xi, z, w1, k = g['xi'], g['z1'], g['w1'], g['k']; q = [ZERO, -ONE, ONE]; qq = mul(q, dif(q)); q2 = mul(q, q); a = ev(J(q2), k)/ev(J(q2), ONE); Q = prod([ZERO, ZERO, ONE], lin(xi), lin(xi))
    la = [ev(dif(shift(Q, i)), k)-a*ev(dif(shift(Q, i)), ONE) for i in range(3)]; g1 = dif(mul(Q, [la[1], -la[0]])); g2 = dif(mul(Q, [la[2], ZERO, -la[0]]))
    pad = lambda f: list(f)+[ZERO]*(7-len(f)); K6 = [pad(f) for f in (J(g1), J(g2), mul(lin(z), g1), mul(lin(z), g2))]
    be = solve1([[pad(g2)[i]]+[-f[i] for f in K6] for i in range(2, 7)], [-pad(g1)[i] for i in range(2, 7)])[0]
    ps = comb((ONE, g1), (be, g2)); f3 = comb((ONE, J(g1)), (g['m'], ps)); return dict(u4=mul(lin(k), qq), a=a, la=la, g1=g1, g2=g2, K6=K6, ps=ps, f=[J(ps), mul(lin(w1), ps), f3])
def left_eq(g, O):
    xi, w1, w2, w3 = (g[s] for s in ('xi', 'w1', 'w2', 'w3')); f = O['f']; G = [J(p) for p in f]
    eq = [ev(J(J(O['u4'])), xi), ev(G[0], w1)-g['t1']*ev(G[0], xi), ev(G[2], w1)-g['t1']*ev(G[2], xi)]
    eq += [ev(G[i], w2)-g['t2']*ev(G[i], xi)-g['m1']*ev(f[i], w1) for i in range(3)]
    return eq+[ev(G[i], w3)-g['t3']*ev(G[i], xi)-g['m2']*ev(f[i], w1)-g['m3']*ev(f[i], w2) for i in range(3)]
def stages8(g, de):
    """functionals nu of 15..18 on 1, t, ..., t^8 (unit d) and the 4 x 8 conditions"""
    n = [g['xi'], g['w1'], g['w2'], g['w3']]; t = [ONE, g['t1'], g['t2'], g['t3']]; lv = [i for i in range(4) if i != de]; pn = [pows(x, 8) for x in n]
    fun = [[pn[l][k]-t[l]*pn[0][k] for k in range(9)] for l in (1, 2, 3)]; eq = []; nus = []; Ps = []
    for j in range(4):
        y = g['y%d' % (15+j)]; p = [g['P%d,%d' % (15+j, i)] for i in range(3)]; M = [g['M%d,%d' % (15+j, i)] for i in range(3+j)]; py = pows(y, 8)
        nu = [py[k]-dot(p, [pn[l][k] for l in lv]) for k in range(9)]
        eq += [nu[k+1]*q_(1, k+1)-dot(M, [f[k] for f in fun]) for k in range(1, 8)]+[dot(p, [(n[l]-y)*t[l] for l in lv])]
        fun.append(nu); nus.append(nu); Ps.append(p)
    return n, t, lv, nus, Ps, eq
def om_(Dd): v0 = [ZERO, ONE, ZERO, (Dd+1)*(-2), (Dd+1)*2, (Dd+1)*q_(-3, 5)]; return v0, J(v0)                  # variable z = s/c
def three(g):
    v0, om = om_(g['D']); u = J(om); return [J(u), comb((ONE, shift(u)), (-g['X']/g['c'], u)), comb((ONE, shift(om, 2)), (-g['e1'], shift(om)), (g['e2'], om), (-g['tp'], u))]
def Bk(f, c, n=8):
    """B(f(s/c), t^k), k = 0..n"""
    ic = pows(1/c, len(f)-1); return [dot(f, [ic[i]*R(BETA[i][k]) for i in range(len(f))]) for k in range(n+1)]
def visible(v, de):
    g = unpack(v); eq = left_eq(g, opening(g)); nus, e2 = (lambda s: (s[3], s[5]))(stages8(g, de)); eq += e2; pd = pows(g['d'], 8)
    for i, f in enumerate(three(g)): b = Bk(f, g['c']); eq += [b[k]-pd[k]*dot([g['mu%d,%d' % (i, j)] for j in range(4)], [nu[k] for nu in nus]) for k in range(1, 9)]
    return eq
# ---------- right half: Lemma A ----------
class Sys:
    def __init__(s, c, A, rows): s.c, s.A, s.rows, s.zeta = list(c), A, rows, []          # rows: [order, functional, row]
    def add(s, j, x, nu, tau=None):
        """use: rows of order >= j-1; the combinations exist (Lemma A) and the square system is regular, so they are the exact ones"""
        use = [r for r in s.rows if r[0] >= j-1]; m = len(use); n = len(s.c); lo = 0
        sol = solve([[r[1][k] for r in use] for k in range(m)], [[nu[k+1]-x*nu[k], nu[k+1]*q_(1, k+1)] for k in range(m)]); cb = lambda q: [dot([sol[l][q] for l in range(m)], [use[l][2][i] for l in range(m)]) for i in range(n)]
        tau = [v/(x-ci) for v, ci in zip(cb(0), s.c)] if tau is None else [tau.get(i, ZERO) for i in range(n)]; z = chk(nu[0]+dot([ONE]*n, tau)); s.zeta.append(z)
        if s.A is not None: gr = cb(1); s.A.append([(gr[i]+dot(tau[i+1:], [s.A[k][i] for k in range(i+1, n)]))/z for i in range(n)])
        s.c.append(x); s.rows = [[o, f, r+[ZERO]] for o, f, r in s.rows]+[[j, nu, [-t for t in tau]+[z]]]
    def mix(s, th, i=3):
        """new stage i+1 = (1-th) stage i+1 + th stage i (from 0)"""
        u = 1/(1-th); col = lambda r: r if len(r) <= i+1 else r[:i]+[r[i]-th*u*r[i+1], u*r[i+1]]+r[i+2:]; s.rows = [[o, f, col(r)] for o, f, r in s.rows]
        if s.A is not None: a, b = s.A[i], s.A[i+1]; s.A = s.A[:i+1]+[[(1-th)*b[l]+th*a[l] for l in range(i)]+[(1-th)*b[i]]]+[col(r) for r in s.A[i+2:]]
def delta(x, n): return pows(x, n)
def I_(x, n): p = pows(x, n+1); return [p[k+1]*q_(1, k+1) for k in range(n+1)]
def dr(x, i, n): p = pows(x, n); return [p[k-i]*(factorial(k)//factorial(k-i)) if k >= i else ZERO for k in range(n+1)]
def interp(nodes, vals):
    out = [ZERO]*len(nodes)
    for i, n in enumerate(nodes):
        if i == 0: continue
        q = prod(*[lin(m) for k, m in enumerate(nodes) if k != i]); e = vals[i]/ev(q, n); out = [a+e*b for a, b in zip(out, q)]
    return out
def visdata(V, de):
    """what does not depend on the hidden parameters. Basis of the 4-dimensional left space: Pi, T_t, T_ct, T_u (physical variable), u = third live profile"""
    g = unpack(V); n, t, lv, nus, Ps, _ = stages8(g, de); d, c = g['d'], g['c']; y = [g['y%d' % j] for j in range(15, 19)]; nd = [ZERO]+[d*x for x in n+y]
    def prof(a): return [ZERO]+[a[i] if i in a else ZERO for i in range(4)]+[dot(p, [a[l] for l in lv]) for p in Ps]   # left profile: values at n_i (dead: 0) and at 15..18
    t_ = prof({l: t[l] for l in lv}); ct = prof({l: t[l]*n[l]*d for l in lv}); u = prof({l: ONE if l == lv[2] else ZERO for l in lv})
    Pi = prod(*[lin(x) for i, x in enumerate(nd) if i != de+1]); T = [interp(nd, f) for f in (t_, ct, u)]; L = [Pi]+T; disc = g['e1']*g['e1']-4*g['e2']; r = disc.sqrt(); a, h = (g['e1']+r)/2, (g['e1']-r)/2
    v0, om = om_(g['D']); uu = J(om); M = [[dot(l, Bk(f, c)) for l in L] for f in (om, shift(om), uu)]
    for pick in range(4):
        try: S = solve([[row[j] for j in range(4) if j != pick] for row in M], [[-row[pick], i0, i1, i2] for row, i0, i1, i2 in zip(M, (1, a, 0), (1, h, 0), (0, 0, 1))]); break
        except ZeroDivisionError: continue
    H = []
    for q in range(4): cc = [S[i][q] for i in range(3)]; cc.insert(pick, R(int(q == 0))); H.append(cc)
    pc = pows(1/c, 8); fu = [[dot(l, BETA[j])*pc[j] for j in range(9)] for l in L]                           # B(z^j, l)
    return dict(g=g, n=n, t=t, lv=lv, nd=nd, prof=(t_, ct, u), L=L, al=T[0][8], disc=disc, a=a, h=h, v0=v0, om=om, u=uu, c=c, D=g['D'], X=g['X'], fun=[[dot(cc, [f[j] for f in fu]) for j in range(9)] for cc in H],
        Hinv=solve(H, [[int(i == j) for j in range(4)] for i in range(4)]), TT={(p, q): dot(mul(T[p], T[q]), [Fr(1, i+1) for i in range(17)]) for p in range(3) for q in range(p+1)}, P=Ps)
def right(G, hid, withA):
    r2, r3, x6, x8, x10, th, w1, w2 = hid; Dd = G['D']; N = 8; z = ZERO; one = ONE
    bb = solve1([[one, one, one], [r2, r3, one], [r2*r2, r3*r3, one]], [q_(1, 2), q_(1, 3), q_(1, 4)]); b2, b3, b4 = bb[0]/r2, bb[1]/r3, bb[2]; b1 = 1-b2-b3-b4
    a43 = b3*(1-r3)/b4; a32 = q_(1, 24)/(b4*a43*r2); a42 = (b2*(1-r2)-b3*a32)/b4; A = [[], [r2], [r3-a32, a32], [1-a42-a43, a42, a43], [b1, b2, b3, b4]] if withA else None      # b A = b(1-c)
    S = Sys([z, r2, r3, one, one], A, [[99, [one]+[z]*N, [one]+[z]*4], [4, [one]*(N+1), [z]*4+[one]], [3, I_(one, N), [b1, b2, b3, b4, z]]])
    d1, d2, d3 = (dr(one, i, N) for i in (1, 2, 3)); o1, o2, o3 = (dr(z, i, N) for i in (1, 2, 3)); g = 12*Dd*(Dd+1); part = lambda x: (1-x)/(1-(1+Dd)*x); x7, x9, x11 = map(part, (x6, x8, x10))
    S.add(4, x6, comb((one, d1), ((1-x6)/x6, o1))); S.add(5, x7, comb((one, d1), (Dd, o1))); S.add(5, x8, comb((1-x9, d2), (-x9*Dd, o2))); S.add(6, x9, comb((one, d2), (Dd, o2)))
    S.add(6, x10, comb((1-x11, d3), (-x11*Dd, o3), (-x11*g, o1))); S.add(7, x11, comb((one, d3), (Dd, o3), (g, o1))); v0, om, u = G['v0'], G['om'], G['u']; pol = [om, shift(om), u, v0, shift(v0), shift(v0, 2), [z, z, z, one]]
    for w in (w1, w2): S.add(7, w, [z]+solve1([[(p[j] if j < len(p) else z) for j in range(1, 8)] for p in pol], [0, 0, 0, 1, w, w*w, 0])+[z])
    yy = prod(v0, lin(w1), lin(w2)); f14 = G['fun'][0]; p0 = dot(f14, shift(yy))/dot(f14, yy)
    for x, f in zip((p0, G['a'], G['h'], G['X']/G['c']), G['fun']): S.add(8, x, f)
    # defect A c - c^2/2 without A: 0, -r2^2/2, at 3', then the rows of order >= 3 annihilate it
    de = [z, -r2*r2/2, a32*r2-r3*r3/2]; de += [-(b2*de[1]+b3*de[2])/b4, z]
    for o, f, r in S.rows[3:]: i = len(de); de.append(-dot(r[:i], de)/r[i])
    de[4] = th*de[3]; S.delta = de; S.mix(th); return S
EQN = ['b t t', 'b t ct', 'b ct ct', 'b t u', 'b ct u', 'b u u', "t(1')", 'bCA t^2']
def hidden(G, hid, full=False, only=None):
    S = right(G, hid, only == 'A'); rows = [r for o, f, r in S.rows if o == 8]; N = range(17); U = [[dot(G['Hinv'][l], [r[i] for r in rows]) for i in N] for l in range(4)]; W = U.pop(0); y = [1-G['c']*x for x in S.c]
    eta = [W[i]/ev(G['L'][0], y[i]) for i in N]; ie = [1/e for e in eta]; out = [dot([U[p][i]*U[q][i] for i in N], ie)-G['TT'][(p, q)] for p, q in ((0, 0), (1, 0), (1, 1), (2, 0), (2, 1), (2, 2))]
    V = [U[0][i]-G['al']*W[i] for i in N]; out += [ev(G['L'][1], y[0])-U[0][0]*ie[0], dot([V[i]*V[i]*S.delta[i] for i in N], ie)]; return (out, S, eta, U, y) if full else out
def read(path):
    L = open(path).read().splitlines(); de = int(L[1].split('de = ')[1].split(';')[0])-1; v, h = ([R(s) for s in L[i].split(' = ')[-1].split()] for i in (1, 2)); T = {}
    for l in L[3:]:
        s = l.split()
        if s and s[0] in ('a', 'b'): T[(int(s[1])-1, int(s[2])-1) if s[0] == 'a' else (35, int(s[1])-1)] = R(s[-1])
    return de, v, h, T
def start(path):
    de, v, h, T = read(path); x, xi, z, w, w3 = v[:5]; ys = v[5:9]; p8, c, Dd, X = v[9:]; d = x/xi; q = [ZERO, -ONE, ONE]; qq = mul(q, dif(q)); g = {'xi': xi, 'z1': z, 'w1': w, 'w3': w3/d, 'm': ZERO, 'd': d, 'c': c, 'D': Dd, 'X': X}
    g['k'] = ev(J(J(shift(qq))), xi)/ev(J(J(qq)), xi); g['w2'] = dot([ONE]*12, [T[(12, j)] for j in range(12)])/d; O = opening(g); ps = J(J(O['ps']))             # w2: node of stage 13 in the file
    g['t1'] = ev(ps, w)/ev(ps, xi); G3 = J(O['f'][2]); Jp = J(O['ps']); g['m'] = -(ev(G3, w)-g['t1']*ev(G3, xi))/(ev(Jp, w)-g['t1']*ev(Jp, xi)); f = opening(g)['f']; G = [J(p) for p in f]; res = []
    (g['t2'], g['m1']), e = lsq([[ev(G[i], xi), ev(f[i], w)] for i in range(3)], [ev(G[i], g['w2']) for i in range(3)]); res.append(e)
    (g['t3'], g['m2'], g['m3']), e = lsq([[ev(G[i], xi), ev(f[i], w), ev(f[i], g['w2'])] for i in range(3)], [ev(G[i], g['w3']) for i in range(3)]); res.append(e)
    n = [g[s] for s in ('xi', 'w1', 'w2', 'w3')]; t = [ONE, g['t1'], g['t2'], g['t3']]; lv = [i for i in range(4) if i != de]; pn = [pows(s, 8) for s in n]; fun = [[pn[l][k]-t[l]*pn[0][k] for k in range(9)] for l in (1, 2, 3)]
    for j in range(4):
        y = ys[j]/d; py = pows(y, 8); M = [[pn[l][k+1]*q_(1, k+1) for l in lv]+[F_[k] for F_ in fun] for k in range(1, 8)]+[[(n[l]-y)*t[l] for l in lv]+[ZERO]*len(fun)]; rhs = [py[k+1]*q_(1, k+1) for k in range(1, 8)]+[ZERO]
        if j == 3: M.append([ONE]+[ZERO]*(2+len(fun))); rhs.append(p8)
        s, e = lsq(M, rhs); res.append(e); g['y%d' % (15+j)] = y; g.update({'P%d,%d' % (15+j, i): s[i] for i in range(3)}); g.update({'M%d,%d' % (15+j, i): s[3+i] for i in range(3+j)}); fun.append([py[k]-dot(s[:3], [pn[l][k] for l in lv]) for k in range(9)])
    pd = pows(d, 8); N = [[pd[k]*f_[k] for f_ in fun[3:]] for k in range(1, 9)]; g.update(e1=ZERO, e2=ZERO, tp=ZERO); fs = three(g); v0, om = om_(Dd); ex = [Bk(f_, c)[1:] for f_ in (shift(om), om, J(om))]
    for i in range(3):
        s, e = lsq([r+([ex[0][k], -ex[1][k], ex[2][k]] if i == 2 else []) for k, r in enumerate(N)], Bk(fs[i], c)[1:]); res.append(e); g.update({'mu%d,%d' % (i, j): s[j] for j in range(4)})
        if i == 2: g['e1'], g['e2'], g['tp'] = s[4:]
    print('   start values from the file; largest least-squares residual', dec(max(res))); return de, [val(g[s]).mid() for s in VN], h, T
def solve_all(path, fix='z1', quiet=False):
    de, v, h, T = start(path); i0 = VN.index(fix); fx = v[i0]; put = lambda w: list(w[:i0])+[fx]+list(w[i0:]); F_ = lambda w: visible(put(w), de); w = v[:i0]+v[i0+1:]
    if len(F_(w)) != 65: raise ValueError
    w = newton(F_, w, 2); krawczyk(F_, w, '1e-60'); V = put(krawczyk(F_, w, '1e-200')); G = visdata(V, de); Gm = visdata([x.mid() for x in V], de); h1 = newton(lambda q: hidden(Gm, q), h, 2); f = lambda q: hidden(G, q); krawczyk(f, h1, '1e-70'); H = krawczyk(f, h1, '1e-170')
    return de, V, H, h, T, G
if __name__ == '__main__':
    fix = sys.argv[3] if len(sys.argv) > 3 else 'z1'; de, V, H, h, T, G = solve_all(sys.argv[1], fix); print('   fixed unknown:', fix, ' dead stage:', 11+de)
    for n, a in zip(VN, V):
        if n[0] not in 'Mm' or n == 'm': print('     %-6s %s' % (n, a))
    print('   discriminant e1^2-4e2 = %s' % G['disc'])
    for n, a, b in zip("r2 r3 x6 x8 x10 th w' w''".split(), H, h): print('     %-4s %s   minus stored: %s' % (n, a, dec((a-b).up())))
    pickle.dump((de, [(a.m, a.r) for a in V+H], P), open(sys.argv[2], 'wb'))
