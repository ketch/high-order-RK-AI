"""The nonlinear systems, with nothing eliminated (CHECK.md, Section 4). Krawczyk's test with balls.
Order 18: opening, 5 unknowns e, k, x8, x1/d, x2/d; join, 20 unknowns (6 nodes and the scale, 6 coefficients a_ij, 8 coefficients of the kernel of the right half).
Order 19: opening, 4 unknowns e, x8, x1/d, x2/d; stage 22, 6 unknowns y5/d, rho_1..rho_5; join, 32 unknowns.
The enclosures of one system enter the next one as balls: the tests are uniform in them."""
from stages import *
K = Balls(); b = K.b; R = b.R
root = os.path.join(here, '..', '..', '..')
FILES = {18: (39, 'realization/moderate/explicit18two/methods/s39_p18_first.txt'), 19: (43, 'realization/moderate/explicit19two/methods/s43_p19_first.txt')}
def table(p):
    s, name = FILES[p]; L = open(os.path.join(root, name)).read().splitlines(); par = [x.split(' = ')[-1].split() for x in L[2:3]+L[3].split(';')]; A = [[Fr(0)]*i for i in range(s)]; w = [None]*s; cnt = 0
    for l in L[4:]:
        q = l.split(); cnt += 1
        if q[0] == 'a': A[int(q[1])-1][int(q[2])-1] = Fr(q[3])
        else: w[int(q[1])-1] = Fr(q[2])
    assert cnt == s*(s+1)//2 and None not in w; return dict(A=A, b=w, c=[sum(r) for r in A], par=[[Fr(x) for x in q] for q in par], s=s)
def lsq(M, v):
    """midpoints, starting values only"""
    M = [[b.mid(x) for x in r] for r in M]; v = [b.mid(x) for x in v]; n = len(M[0]); sc = [b.biggest(r).mid() for r in M]; M = [[(x/q).mid() for x in r] for r, q in zip(M, sc)]; v = [(x/q).mid() for x, q in zip(v, sc)]
    return [b.mid(x) for x in b.solve1([[b.dot([r[i] for r in M], [r[j] for r in M]).mid() for j in range(n)] for i in range(n)], [b.dot([r[i] for r in M], v).mid() for i in range(n)])]
def isolate(F, x0, r, steps=2, log=print, shift=None):
    x = b.newton(F, [R(v) for v in x0], steps, log) if steps else [b.mid(v) for v in x0]
    if shift: x = list(x); x[shift[0]] = x[shift[0]]+R(shift[1])
    X = b.krawczyk(F, x, r, log)
    return X if shift or not steps else b.krawczyk(F, b.newton(F, x, 2, log), R(r)*R('1e-170'), log)      # the same zero, in a smaller box
def v0_of(k, e): u, h, w = v0_parts(k); return com((1, [R(0), R(1)]), (e, w)), h
def start_e(k): u, h, w = v0_parts(k); n = nu7(k, 5); return (-n[1]/ap(n, w)).mid()
def sc(f, d): q = pw(d, len(f)-1); return [a/p for a, p in zip(f, q)]             # f(t/d)

# ---------- opening ----------
def open18(tb, r='1e-150', log=print, **kw):
    """nu_7(v0) = nu_8(v0) = 0 (second one multiplied by h(1)); (Jom)(x1) = (J^2 om)(x1) = (J^2 om)(x2) = 0"""
    d = R(tb['par'][0][0]); c = tb['c']; k, x1, x2, x8 = [b.mid(R(c[i])/d) for i in (5, 14, 15, 7)]
    def F(z): e, k, x8, x1, x2 = z; v, h = v0_of(k, e); j = J(J(v)); G = J(j); one = R(1); return [ap(nu7(k, 5), v), ev(v, x8)*ev(h, one)-ev(h, x8)*ev(v, one), ev(j, x1), ev(G, x1), ev(G, x2)]
    return isolate(F, [start_e(k), k, x8, x1, x2], r, log=log, **kw)
def open19(tb, r='1e-150', log=print, **kw):
    d = R(tb['par'][0][1]); k = R(tb['par'][0][0]); c = tb['c']; x1, x2, x8 = [b.mid(R(c[i])/d) for i in (16, 17, 7)]
    def F(z): e, x8, x1, x2 = z; v, h = v0_of(k, e); G = J(J(J(v))); one = R(1); return [ap(nu7(k, 5), v), ev(v, x8)*ev(h, one)-ev(h, x8)*ev(v, one), ev(G, x1), ev(G, x2)]
    return [k]+isolate(F, [start_e(k), x8, x1, x2], r, log=log, **kw)

# ---------- kernel of the right half as functionals on polynomials in t ----------
def kernel_values(f, c, D, X, r3, r4):
    """B(g,f) for g = J^2 om, (z-X)Jom, (z^2+bz+a)om+k Jom, zv+b4 v+(c0+c1 z)om+c2 Jom"""
    v, om = right_pol(D); m = moments(f, c, 8); B = lambda g: ap(m, g); Jo = J(om); o = [B(om), B(sh(om)), B(sh(om, 2))]; jo = B(Jo); a, b_, k = r3; c0, c1, c2, b4 = r4
    return [B(J(Jo)), B(sh(Jo))-X*jo, o[2]+b_*o[1]+a*o[0]+k*jo, B(sh(v))+b4*B(v)+c0*o[0]+c1*o[1]+c2*jo]
def raw(f, c, D):
    v, om = right_pol(D); m = moments(f, c, 8); B = lambda g: ap(m, g); Jo = J(om); return dict(o0=B(om), o1=B(sh(om)), o2=B(sh(om, 2)), j=B(Jo), zj=B(sh(Jo)), jj=B(J(Jo)), v=B(v), zv=B(sh(v)))

# ---------- join, order 18 ----------
def flag18(z, xi, y1):
    d, x3, x4, y2, y3, y4, a21, a31, a32, a41, a42, a43 = z[:12]; p4 = [R(0), R(1)]
    for x in (d*xi[0], d*xi[1], x3, x4): p4 = tm(p4, x)
    p3 = tm(p4, y4); p2 = tm(p3, y3); p1 = tm(p2, y2); return [p1, p2, p3, p4], [tm(p1, y1), J(p1), com((1, J(p2)), (-a21, p1)), com((1, J(p3)), (-a31, p1), (-a32, p2)), com((1, J(p4)), (-a41, p1), (-a42, p2), (-a43, p3))]
def join18(tb, op, r='1e-120', log=print, change=None, steps=2, **kw):
    d, x3, x4, c, D, y1 = [R(x) for x in tb['par'][0]]; xi = op[3:5]; nd = tb['c']; y2, y3, y4 = [R(nd[i]) for i in (20, 19, 18)]
    def F(z):
        out = [q for f in flag18(z, xi, y1)[1] for q in kernel_values(f, c, D, z[12], z[13:16], z[16:20])]
        if change: out[change[0]] = out[change[0]]+R(change[1])
        return out
    # starting values: linear steps with midpoints
    z0 = [d, x3, x4, y2, y3, y4]+[R(0)]*6; xm = [b.mid(x) for x in xi]; (p1, p2, p3, p4), V = flag18(z0, xm, y1); r_ = lambda f: raw(f, c, D); q = r_(V[0]); X = (q['zj']/q['j']).mid(); R2 = lambda f: r_(f)['zj']-X*r_(f)['j']; a21 = (R2(J(p2))/R2(p1)).mid()
    al = lambda f: r_(f)['jj']; a32 = (al(J(p3))/al(p2)).mid(); a31 = ((R2(J(p3))-a32*R2(p2))/R2(p1)).mid(); z0[6:9] = [a21, a31, a32]; V = flag18(z0, xm, y1)[1]; q = [r_(f) for f in V[:4]]; r3 = lsq([[u['o0'], u['o1'], u['j']] for u in q], [-u['o2'] for u in q])
    def tail(a43): a42 = (al(J(p4))-a43*al(p3))/al(p2); a41 = (R2(J(p4))-a42*R2(p2)-a43*R2(p3))/R2(p1); return [a41.mid(), a42.mid(), R(a43)]
    def e3(a43): z = z0[:9]+tail(a43); u = r_(flag18(z, xm, y1)[1][4]); return u['o2']+r3[1]*u['o1']+r3[0]*u['o0']+r3[2]*u['j']
    f0, f1 = e3(R(0)), e3(R(1)); z0[9:12] = tail((f0/(f0-f1)).mid()); q = [r_(f) for f in flag18(z0, xm, y1)[1]]; r4 = lsq([[u['o0'], u['o1'], u['j'], u['v']] for u in q], [-u['zv'] for u in q]); z0 = z0+[X]+r3+r4
    Z = isolate(F, z0, r, steps, log, **kw); ps, V = flag18(Z, xi, y1); return dict(c=c, D=D, d=Z[0], X=Z[12], r3=Z[13:16], r4=Z[16:20], ps=ps, V=V, y=[y1]+list(Z[3:6]), xs=[xi[0], xi[1], Z[1]/Z[0], Z[2]/Z[0]], Z=Z, F=F)

# ---------- stage 22 and join, order 19 ----------
def left_space(xs, s):
    p = [R(0), R(1)]
    for x in xs: p = tm(p, x)
    T = [R(0)]+b.solve1([pw(x, 5)[1:] for x in xs], s); return T, p
def stage22(tb, xs, s, r='1e-110', log=print, change=None, **kw):
    """f(y)+sum rho_j f(x_j) is 0 on J<T,p,tp,t^2p,t^3p> and on (t-y)T (on (t-y)t^i p it is 0 anyway)"""
    T, p = left_space(xs, s); JL = [J(f) for f in (T, p, sh(p), sh(p, 2), sh(p, 3))]; vals = [[ev(f, x) for x in xs] for f in JL]; y = b.mid(R(tb['c'][21])/R(tb['par'][0][1])); rho = [x.mid() for x in b.solve1([[b.mid(a) for a in q] for q in vals], [-b.mid(ev(f, y)) for f in JL])]
    def F(z):
        out = [ev(f, z[0])+sum((a*q for a, q in zip(z[1:], w)), R(0)) for f, w in zip(JL, vals)]+[sum((a*(x-z[0])*t for a, x, t in zip(z[1:], xs, s)), R(0))]
        if change: out[change[0]] = out[change[0]]+R(change[1])
        return out
    Z = isolate(F, [y]+rho, r, log=log, **kw); return Z[0], Z[1:], T, p
def flag19(z, B, y1, piv):
    """z = d, c, D, X, r3(3), r4(4), flag(6), a21,a31,a32,a41,a42,a43, e21,..,e43, y2,y3,y4"""
    d = z[0]; Bd = [sc(f, d) for f in B]; u = z[11:17]; i, j, k, m = piv; l1 = com((1, Bd[i]), (u[0], Bd[j]), (u[1], Bd[k]), (u[2], Bd[m])); l2 = com((1, Bd[j]), (u[3], Bd[k]), (u[4], Bd[m])); l3 = com((1, Bd[k]), (u[5], Bd[m])); l = [l1, l2, l3, Bd[m]]; a, e = z[17:23], z[23:29]; y = [y1]+list(z[29:32]); V = []; n = 0
    for q in range(4): V.append(com((1, J(l[q])), *[(-a[n+w], l[w]) for w in range(q)])); V.append(com((1, tm(l[q], y[q])), *[(-e[n+w], l[w]) for w in range(q)])); n += q
    return l, V, y
def join19(tb, B, r='1e-90', log=print, change=None, steps=3, **kw):
    k, d, x3, x4, x5, c, D, y2, y1 = [R(x) for x in tb['par'][0]]; nd = [R(x) for x in tb['c']]; Bm = [[b.mid(x) for x in f] for f in B]; y = [y1, y2, nd[23], nd[22]]
    # y_1..y_4 are the nodes of the stages 26, 25, 24, 23. Starting values: linear steps with midpoints
    r_ = lambda f: raw([b.mid(x) for x in f], c, D); Bd = [[b.mid(x) for x in sc(f, d)] for f in Bm]; al = lambda f: r_(f)['jj']; M = [[al(f) for f in Bd], [al(J(f)) for f in Bd], [al(sh(f)) for f in Bd]]
    def dual(v):                                                                   # combination with coefficient 1 at Bd[3]: kernel; or 0 at Bd[3]
        w = b.solve1([[q[i].mid() for i in range(3)] for q in M], [(R(v[i])-(M[i][3] if v[3] else 0)).mid() for i in range(3)]); return [x.mid() for x in w]+[R(v[3])]
    co = lambda w: [b.mid(x) for x in com(*zip(w, Bd))]; w1 = dual([0, 0, 0, 1]); wa, wg, wt = dual([1, 0, 0, 0]), dual([0, 1, 0, 0]), dual([0, 0, 1, 0]); w2 = [(p+y2*q).mid() for p, q in zip(wa, wt)]; l1, l2 = co(w1), co(w2)
    q = r_(tm(l1, y1)); X = (q['zj']/q['j']).mid(); R2 = lambda f: r_(f)['zj']-X*r_(f)['j']; red = lambda f: [b.mid(x) for x in com((1, f), (-(R2(f)/R2(l1)).mid(), l1))]; V = [r_(f) for f in (J(l1), tm(l1, y1), red(J(l2)), red(tm(l2, y2)))]
    r3 = lsq([[u['o0'], u['o1'], u['j']] for u in V], [-u['o2'] for u in V]); r4 = lsq([[u['o0'], u['o1'], u['j'], u['v']] for u in V], [-u['zv'] for u in V]); kv = lambda f: [x.mid() for x in kernel_values([b.mid(x) for x in f], c, D, X, r3, r4)]
    g, t = co(wg), co(wt); ka, kb = kv(red(com((1, J(g)), (-1, l2)))), kv(red(J(t))); h = lsq([[x] for x in kb[2:]], [-x for x in ka[2:]])[0]; w3 = [(p+h*q_).mid() for p, q_ in zip(wg, wt)]; W = [w1, w2, w3, wt]
    # echelon form of the flag with respect to the basis B
    piv = []; E = []
    for w in W:
        w = list(w)
        for pv, u in zip(piv, E): f = w[pv]; w = [(p-f*q_).mid() for p, q_ in zip(w, u)]
        best = None
        for i in range(4):
            if i not in piv and (best is None or abs(w[i]) > abs(w[best])): best = i
        piv.append(best); E.append([(p/w[best]).mid() for p in w])
    i, j, kk, m = piv; flag = [E[0][j], E[0][kk], E[0][m], E[1][kk], E[1][m], E[2][m]]; l = [co(u) for u in E]; kl = [kv(f) for f in l]; a, e = [], []
    for q_ in range(1, 4):
        for out, f in ((a, J(l[q_])), (e, tm(l[q_], y[q_]))): out += lsq([[kl[w][s] for w in range(q_)] for s in range(4)], kv(f))
    z0 = [d, c, D, X]+r3+r4+flag+a+e+y[1:]
    def F(z):
        out = [q for f in flag19(z, B, y1, piv)[1] for q in kernel_values(f, z[1], z[2], z[3], z[4:7], z[7:11])]
        if change: out[change[0]] = out[change[0]]+R(change[1])
        return out
    Z = isolate(F, z0, r, steps, log, **kw); l, V, y = flag19(Z, B, y1, piv); return dict(c=Z[1], D=Z[2], d=Z[0], X=Z[3], r3=Z[4:7], r4=Z[7:11], ps=l, V=V, y=y, Z=Z, piv=piv, F=F)
def all18(log=print):
    tb = table(18); op = open18(tb, log=log); G = join18(tb, op, log=log); G.update(tb=tb, e=op[0], k=op[1], x8=op[2]); return G
def all19(log=print, part=None):
    tb = table(19); k, e, x8, x1, x2 = open19(tb, log=log); xs = [x1, x2]+[R(x) for x in tb['par'][0][2:5]]; v, h = v0_of(k, e); dat = data19(K, v, J(v), xs); y5, rho, T, p = stage22(tb, xs, dat['s'], log=log)
    nu = lambda f: ev(f, y5)+sum((r*ev(f, x) for r, x in zip(rho, xs)), R(0))
    B = [com((1, T), (-nu(T)/ev(p, y5), p)), tm(p, y5), sh(tm(p, y5)), sh(tm(p, y5), 2)]                # basis of L_a = kernel of nu_22 in L (nu_22(p) = p(y5) is not 0)
    if part == 'B': return tb, B, xs, dat
    G = join19(tb, B, log=log); G.update(tb=tb, k=k, e=e, x8=x8, xs=xs, dat=dat, y5=y5, rho=rho, T=T, p=p, B=B); return G
if __name__ == '__main__':
    import time
    for p, f in ((18, all18), (19, all19)):
        t0 = time.time(); print('order', p); G = f(); print('   d', G['d'].str(30), ' X', G['X'].str(15), ' y', [x.str(12) for x in G['y']], ' time %.1f s' % (time.time()-t0))
