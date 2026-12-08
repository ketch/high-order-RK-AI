"""Order 20, first part: seed of order 9 with 13 stages, endpoint, stages S6, S7, T, H1, H2, three marks. 16 equations in 16 unknowns (the authors: 11), uniform in the enclosure of the
joint zero (joint20.py). Six parameters are fixed at the values given by the stored decimals. Differences from seed20.py / front20.py: classical opening from quadrature and bA = b(1-c), the early conditions with their
coefficients as unknowns, stage 6' with its defect as sixth unknown, predecessor rows from a fixed integer projection (no pivot columns), the quadratic conditions as the order condition of one tree,
r (Ac^3)^2 = nu(t^8)/16, with the full tableau. usage: pred20.py JOINT.pkl FIRST.json CHAIN.json SEED.txt GAUGES.json OUT.pkl BITS [AUTHORS.json | controls]"""
import sys, pickle, random
import joint20 as jt
from joint20 import *
NV = 'c2 c3 c4 c5 c6 c7 a32 a42 a43 a76 r2 r3 r4 r6 th b10 y6'.split(); EX = 'l mu0 mu1 nu0 nu1'.split()
def classical(x, y, d):
    """rows 2'..5' of the opening with nodes 0, x, y, d, d, from b (quadrature), bA = b(1-c) and the condition of order 4"""
    x, y = x/d, y/d; one = R(1); b = solve1([[one, one, one, one], [R(0), x, y, one], [R(0), x*x, y*y, one], [R(0), x*x*x, y*y*y, one]], [1, Fr(1, 2), Fr(1, 3), Fr(1, 4)]); a43 = b[2]*(1-y)/b[3]; a32 = 1/(24*b[2]*x*(1-y)); a42 = (b[1]*(1-x)-b[2]*a32)/b[3]
    return [[], [d*x], [d*(y-a32), d*a32], [d*(1-a42-a43), d*a42, d*a43], [d*t for t in b]]
act = lambda A, v: [dot(r, v[:len(r)]) if r else R(0) for r in A]; pw = lambda v, k: [pows(x, k)[k] for x in v]; had = lambda a, b: [x*y for x, y in zip(a, b)]; sub = lambda a, b: [x-y for x, y in zip(a, b)]
def seed(v, ex):
    """A, b, c and the equations: 6 early, 1 for l, 3 moments of d, 3 pairings (13 equations; 5 of the unknowns are in ex)"""
    Z, O = R(0), R(1); c = [Z]+v[:6]; a32, a42, a43, a76, r2, r3, r4, r6, th, b10 = v[6:16]; l, mu0, mu1, nu0, nu1 = ex; A = [[], [c[1]], [c[2]-a32, a32], [c[3]-a42-a43, a42, a43]]; q = sub(act(A, c), [x*x/2 for x in c]); cq = had(c, q); Aq = act(A, q); w = sub(act(A, pw(c, 2)), [x/3 for x in pw(c, 3)])
    eq = [e for i in (1, 2, 3) for e in (Aq[i]-mu0*q[i]-mu1*cq[i], w[i]-nu0*q[i]-nu1*cq[i])]; q = q[:4]+[Z]*3; cq = cq[:4]+[Z]*3; c3 = pw(c, 3); inp = [[O]*7, c, pw(c, 2), q, [s-l*t for s, t in zip(cq, c3)]]
    for i in (4, 5, 6):
        x = c[i]; t = [x, x*x/2, x*x*x/3, Z, -l*x**4/4]; M = [f[:i] for f in inp]
        if i == 4: r = solve1(M[:4], t[:4]); eq.append(dot(r, M[4])-t[4])
        elif i == 5: r = solve1(M, t)
        else: r = solve1([f[:5] for f in M], [s-f[5]*a76 for f, s in zip(M, t)])+[a76]
        A.append(r)
    r = [Z, r2, r3, r4, r4]; B = classical(r2, r3, r4); B[4] = [(1-th)*s+th*t for s, t in zip(B[4], B[3]+[Z])]; u = sub([x*x/2 for x in r], act(B, r)); ru = had(r, u); fit = lambda Y, n: solve1([pows(r[i], n-1) for i in range(1, n+1)], [Y[i]/u[i] for i in range(1, n+1)])
    Ps = [fit(sub(act(B, pw(r, 2)), [x/3 for x in pw(r, 3)]), 2), fit(sub(act(B, pw(r, 3)), [x/4 for x in pw(r, 4)]), 3), fit(act(B, u), 2), fit(act(B, ru), 3)]; x = r6; gi = [pw(r, 2), pw(r, 3), u, ru]      # at stages 2', 3', 4'; at 5' it follows
    sol = solve1([[O]*5+[Z], r+[O]]+[g+[-ev(p, x)] for g, p in zip(gi, Ps)], [x, x*x/2, x**3/3, x**4/4, Z, Z]); B.append(sol[:5]); u = u+[sol[5]]; r = r+[r6]
    c = c+[1-t for t in reversed(r)]; s = [1-t for t in c]; live = [0, 4, 5, 6, 7, 8, 10, 11, 12]; b = [Z]*13; P = [pows(t, 8) for t in s]
    for i, t in zip(live, solve1([[P[i][k] for i in live] for k in range(9)], [Fr(1, k+1) for k in range(9)])): b[i] = t
    b[9] = b10; b[8] = b[8]-b10; d = [Z]*7+[b[i]*u[12-i] for i in range(7, 13)]; lf = [0, 4, 5, 6]
    for i, t in zip(lf, solve1([[P[i][k] for i in lf] for k in range(4)], [-dot(d[7:], [P[i][k] for i in range(7, 13)]) for k in range(4)])): d[i] = t
    eq += [dot(d, [p[k] for p in P]) for k in (4, 5, 6)]; In = [[b[i]*P[i][k] for i in range(13)] for k in range(4)]+[d, had(d, s)]; Out = [had(In[0], s), [t*p[2]/2-e for t, p, e in zip(b, P, d)]]+[[t*p[k+1]/(k+1)+e*ev(Ps[k-2], x) for t, p, e, x in zip(b, P, d, s)] for k in (2, 3)]+[[e*ev(Ps[k], x) for e, x in zip(d, s)] for k in (2, 3)]
    lk = solve([[f[i] for i in range(7, 13)] for f in In], [[g[j]-dot([f[i] for i in range(j+1, 7)] or [Z], [A[i][j] for i in range(j+1, 7)] or [Z]) for j in range(7)] for f, g in zip(In, Out)])
    for i in range(7, 13): A.append(lk[i-7]+[b[j]*B[12-j][12-i]/b[i] for j in range(7, i)])
    t = sub(act(A, pw(c, 3)), [x/4 for x in pw(c, 4)]); eq += [dot(In[0], had([p[4] for p in P], t)), dot(d, had([p[2] for p in P], t)), dot(b, had(t, t))]; return A, b, c, t, d, In, Out, eq, (q+[Z]*6, l)
proj = lambda j, m: (lambda g: [[g.randint(-9, 9) for _ in range(m)] for _ in range(j+1)])(random.Random(1000*j+m)); DEG = 11
class Pred:
    """stages after the seed, from Lemma A of BUILD; the new rows are independent of the old ones, so the weights of a predecessor row are unique and a projection of the moment equations with a regular matrix gives them"""
    def __init__(s, A, b, c, dead):
        s.A = [list(r) for r in A]+[list(b)]; s.c = list(c)+[R(1)]; n = len(s.c); un = lambda i: [R(int(i == k)) for k in range(n)]; s.dead = dead; s.q = len(b); s.rows = [(99, [R(int(i == 0)) for i in range(DEG)], un(0)), (9, [R(1)]*DEG, un(n-1))]+[(8-k, [R(Fr(1, i+k+1)) for i in range(DEG)], [x*pows(y, k)[k] if not x.is0() else x for x, y in zip(b, c)]+[R(0)]) for k in range(9)]
    def row(s, j, target):
        use = [(f, r) for o, f, r in s.rows if o >= j]; m = len(use); N = proj(j, m); Pj = lambda f: [dot([N[k][l] for k in range(j+1)], f[:j+1]) for l in range(m)]; F_ = [Pj(f) for f, r in use]; w = solve1([[F_[a][l] for a in range(m)] for l in range(m)], Pj(target)); return [dot([a for a, (f, r) in zip(w, use) if i < len(r)], [r[i] for f, r in use if i < len(r)]) for i in range(len(s.c))]
    def stage(s, o, x, f, same=None, mark=False):
        n = len(s.c); g = s.row(o-1, nJ(f)); m = [R(0)]*n
        if not mark:
            e = s.row(o-1, ns(f, x)); s.last = e
            for i in range(n):
                if i == same or i in s.dead: continue
                m[i] = e[i]/(x-s.c[i])
        z = f[0]+dot([R(1)]*n, m); s.A.append([(g[i]+dot([m[k] for k in range(i+1, n)] or [R(0)], [s.A[k][i] for k in range(i+1, n)] or [R(0)]))/z for i in range(n)]); s.c.append(x); r = [-a for a in m]+[z]; s.rows.append((o, f, r)); return r
def gauge(B, ref):
    """the combination of the functionals B that agrees with ref in len(B) coordinates"""
    M = [[f[i] for f in B] for i in range(len(ref))]; ids = pick(M, len(B)); w = solve1([M[i] for i in ids], [ref[i] for i in ids]); g = [dot(w, r) for r in M]; return g, biggest([x-y for x, y in zip(g, ref)])
def functionals20(VL, refs):
    M1, M2, M3, T, H1, q, f, g = left_objects(VL); s, n1, n2 = VL[0], VL[10], VL[11]; mo = lambda k, n: [R(Fr(1, i+k+1)) for i in range(n+1)]; e0 = lambda n: [R(int(i == 0)) for i in range(n+1)]; e1 = lambda n: [R(1)]*(n+1); w = [e0(6), e1(6), mo(0, 6), mo(1, 6), mo(2, 6)]; i, k = 5, 6; S = [R(0)]*7; S[i], S[k] = -q[k], q[i]
    out = [gauge(w+[S], refs[0]), gauge([e0(7), e1(7), mo(0, 7), mo(1, 7), nJ(T)], refs[1]), gauge([e0(8), e1(8), mo(0, 8), T], refs[2]), gauge([T, H1], refs[3][:9]), gauge([M1, M2, M3], refs[4][:9])]; print('   distance of the functionals of S6, S7, T, H1, H2 from the stored representatives:', *[small(e) for _, e in out]); return [f for f, _ in out], [s, s, n1, n2]
def prepare(v, ex, fs, ns_):
    A, b, c, t, d, In, Out, eq, q = seed(v, ex); P = Pred(A, b, c, (1, 2, 3)); rr = [P.stage(6, v[16], fs[0]), P.stage(7, ns_[0], fs[1]), P.stage(8, ns_[1], fs[2], same=15)]; P.same = P.last[15]; rr += [P.stage(8, ns_[2], fs[3]), P.stage(8, ns_[3], fs[4])]; return A, b, c, t, d, In, Out, eq, P, rr, q
def quad(P, rr, fs): a = act(P.A, pw(P.c, 3)); a2 = had(a, a); return [dot(r, a2[:len(r)])-f[8]*Fr(1, 16) for r, f in zip(rr[2:], fs[2:])]
def data(fn):
    A = [[Fr(0)]*13 for _ in range(13)]; b = [Fr(0)]*13; y6 = None
    for ln in open(fn):
        w = ln.split()
        if w[:2] == ['#', 'y6']: y6 = Fr(w[2])
        if w[0] == 'a': A[int(w[1])-1][int(w[2])-1] = Fr(w[3])
        if w[0] == 'b': b[int(w[1])-1] = Fr(w[2])
    c = [sum(r) for r in A]; r = [1-x for x in reversed(c)]; B = [[A[12-j][12-i]*b[12-j]/b[12-i] for j in range(i)] for i in range(6)]; u = [x*x/2-sum(p*q for p, q in zip(k, r)) for x, k in zip(r, B)]; v = c[1:7]+[A[2][1], A[3][1], A[3][2], A[6][5], r[1], r[2], r[3], r[5], u[4]/u[3], b[9], y6]
    q = [sum(a*x for a, x in zip(k, c))-y*y/2 for k, y in zip(A[:5], c)]; cq = [x*y for x, y in zip(c, q)]; ap_ = lambda f: [sum(a*x for a, x in zip(k, f)) for k in A[:5]]; l = ap_(cq)[4]/(ap_([x**3 for x in c])[4]-c[4]**4/4); ex = [l]
    for Y in (ap_(q), [p-x**3/3 for p, x in zip(ap_([x*x for x in c]), c)]): D_ = q[1]*cq[2]-q[2]*cq[1]; ex += [(Y[1]*cq[2]-Y[2]*cq[1])/D_, (q[1]*Y[2]-q[2]*Y[1])/D_]
    return A, b, v, ex
if __name__ == '__main__':
    setprec(int(sys.argv[7])); K, A_, D_ = setup(*sys.argv[2:4]); v0 = start(A_, D_); VL = [loadx(t) for t in pickle.load(open(sys.argv[1], 'rb'))][:17]; refs = [list(map(R, f)) for f in json.load(open(sys.argv[5]))]; fs, nodes = functionals20(VL, refs); As, bs_, v, ex = data(sys.argv[4]); v = list(map(R, v)); ex = [mid(R(x)) for x in ex]
    def full(v, ex): o = prepare(v, ex, fs, nodes); return o[7]+quad(o[8], o[9], fs)
    f = full(v, ex); print('   equations', len(f), 'residuals at the stored decimals <=', small(biggest(f))); _, Jm = jac(lambda w: full(w[:17], w[17:]), v+ex); T = [[mid(Jm[i][j]) for i in range(16)] for j in range(22)]; order = [17, 18, 19, 20, 21]; cols = list(order)
    # choose the 11 parameters that are solved for: complete the 5 extra unknowns by pivoting on the transposed Jacobian
    Tt = [T[j] for j in order]; rest = list(range(17))
    M = [list(r) for r in T]
    def elim(p):
        k = max(range(16), key=lambda k: float(abs(M[p][k]).str(12, radius=False)) if k not in used else -1); used.append(k); w = M[p][k]
        for j in range(22):
            if j != p and j not in done: q = M[j][k]/w; M[j] = [(a-q*b).mid() for a, b in zip(M[j], M[p])]
        done.append(p)
    used, done = [], []
    for p in order: elim(p)
    while len(done) < 16: elim(max((j for j in rest if j not in done), key=lambda j: max(float(abs(M[j][k]).str(12, radius=False)) for k in range(16) if k not in used)))
    ids = sorted(j for j in done if j < 17); fixed = [j for j in range(17) if j not in ids]
    if len(sys.argv) > 8 and sys.argv[8] != 'controls': ids = json.load(open(sys.argv[8]))['ids']; fixed = [j for j in range(17) if j not in ids]
    print('   fixed parameters:', *[NV[j] for j in fixed])
    def put(w): x = list(v); [x.__setitem__(j, t) for j, t in zip(ids, w)]; return x, w[11:]
    F = lambda w: full(*put(w)); x = newton(F, [v[j] for j in ids]+ex, 5)
    if sys.argv[8:] == ['controls']:
        eps = R('1e-40')
        def attempt(name, f):
            try: f(); print('   CONTROL', name, ': PASSED')
            except ArithmeticError as e: print('   CONTROL', name, ': rejected,', e)
        attempt('unchanged', lambda: krawczyk(F, x, '1e-72'))
        for i in (0, 5, 10, 12): attempt('center, unknown %d + 1e-40' % i, lambda: krawczyk(F, x[:i]+[x[i]+eps]+x[i+1:], '1e-72'))
        for i in (0, 6, 8, 11, 12, 13, 14, 15): attempt('1e-40 added to equation %d' % (i+1), lambda: krawczyk(lambda w: [t+eps if k == i else t for k, t in enumerate(F(w))], x, '1e-72'))
        for i in range(5): old = fs[i]; fs[i] = [t+eps if k == 4 else t for k, t in enumerate(old)]; attempt('functional %d + 1e-40 in one value' % i, lambda: krawczyk(F, x, '1e-72')); fs[i] = old
        # each condition violated and the others solved again: which order fails?
        for i, nm in ((7, 'moment 4 of d'), (10, 'b r^4 t'), (11, 'd r^2 t'), (12, 'b t^2'), (13, 'T t^2'), (14, 'H1 t^2'), (15, 'H2 t^2')):
            G = lambda w: [t-R('1e-20') if k == i else t for k, t in enumerate(F(w))]; y = newton(G, x, 9, log=lambda *a, **k: 0); o = prepare(*put(y), fs, nodes); Dt = trees(o[0], o[1], 9, -300, log=lambda *a, **k: 0); P = o[8]
            for m in VL[2:5]: P.stage(9, m, pows(m, DEG-1), mark=True)
            B = [P.row(8, [R(int(a == k)) for a in range(9)]) for k in range(9)]; res = []
            for wd in (True, False): Sp = spans(P.A, 8, -300, wd); res.append([small(biggest([dot(B[r], u[:-1])-(u[-1] if r == k else 0) for r in range(9) for u in Sp[k][0]])) for k in range(9)])
            print('   CONTROL %s = 1e-20: seed, largest defects orders 8, 9: %s %s; dense rows, words of length 7, 8: %s %s; forests with 7, 8 vertices: %s %s' % (nm, small(Dt[7]), small(Dt[8]), *res[0][7:], *res[1][7:]), flush=True)
        sys.exit()
    krawczyk(F, x, '1e-72'); W = krawczyk(F, x, '1e-300'); V, exV = put(W); A, b, c, t, d, In, Out, eq, P, rr, (q, l) = prepare(V, exV, fs, nodes)
    print('   largest distance of the seed from the stored decimals', small(biggest([x-R(y) for r, s in zip(A, As) for x, y in zip(r, s)]+[x-R(y) for x, y in zip(b, bs_)])), '; b = 0 exactly at stages', [i+1 for i in range(13) if b[i].is0()], '; smallest other |b|', small(least([x for x in b if not x.is0()])))
    live = [i for i in range(13) if i not in (1, 2, 3)]; E = lambda f, g: biggest([x-y for i, (x, y) in enumerate(zip(act(A, f), g)) if i in live]); cqm = [x*y-l*z for x, y, z in zip(c, q, pw(c, 3))]
    fw = [(x-y).has0() for f, g in (([R(1)]*13, c), (c, [x*x/2 for x in c]), (pw(c, 2), [x/3 for x in pw(c, 3)]), (q, [R(0)]*13), (cqm, [-l*x/4 for x in pw(c, 4)])) for i, (x, y) in enumerate(zip(act(A, f), g)) if i in live]; assert all(fw) and len(fw) == 50
    print('   [I] the five forward actions at the live stages, largest |residual|:', *[small(e) for e in (E([R(1)]*13, c), E(c, [x*x/2 for x in c]), E(pw(c, 2), [x/3 for x in pw(c, 3)]), E(q, [R(0)]*13), E(cqm, [-l*x/4 for x in pw(c, 4)]))]); print('   [I] the six backward actions, all 13 columns:', *[small(biggest([dot([f[i] for i in range(j+1, 13)] or [R(0)], [A[i][j] for i in range(j+1, 13)] or [R(0)])-g[j] for j in range(13)])) for f, g in zip(In, Out)])
    print('   profile t at the live stages:', *[t[i].str(5, radius=False) for i in live]); print('   entry of the multiplication row of T at S7 (0 by proof):', P.same.str(3)); marks = VL[2:5]
    for m in marks: P.stage(9, m, pows(m, DEG-1), mark=True)
    B = [P.row(8, [R(int(i == k)) for i in range(9)]) for k in range(9)]; n = len(P.c); print('   nine independent rows of order >= 8 (regular solve): dense order 9; stages', n); te = sub(act(P.A, pw(P.c, 3)), [x/4 for x in pw(P.c, 4)]); print('   r t^2 for T, H1, H2:', *[dot(r, had(te, te)[:len(r)]).str(3) for r in rr[2:]], '; sum |r| t^2:', *[small(dot([abs(x) for x in r], had(te, te)[:len(r)])) for r in rr[2:]])
    eqn = [(i+1, k+1) for i in range(n) for k in range(i) if (P.c[i]-P.c[k]).has0()]; print('   nodes not certified different:', eqn, '; smallest other distance', small(least([P.c[i]-P.c[k] for i in range(n) for k in range(i) if (i+1, k+1) not in eqn])), '; max|a|', small(biggest([x for r in P.A for x in r])), '; largest radius', small(biggest([x.rad() for r in P.A+B for x in r])))
    print('   [N] seed, all rooted trees by spans:'); trees(A, b, 9, -600); S = spans(P.A, 9, -600); mk = [(R(1), 13)]+list(zip(marks, (19, 20, 21)))
    for k in range(10): print('   [N] predictor, forests with %d vertices: dense rows %s, marks %s' % (k, small(biggest([dot(B[r], u[:-1])-(u[-1] if r == k else 0) for r in range(9) for u in S[k][0]])), small(biggest([dot(P.A[i], u[:len(P.A[i])])-u[-1]*m**(k+1)/(k+1) for m, i in mk for u in S[k][0]]))))
    pickle.dump([[[dumpx(x) for x in r] for r in M] for M in (P.A, B, [marks])], open(sys.argv[6], 'wb'))
    if len(sys.argv) > 8:
        adj, L, Bj, mj = json.load(open(json.load(open(sys.argv[8]))['blocks'])); pad = lambda r: list(r)+[R(0)]*(n-len(r)); cmp = lambda U, Q: '%d of %d (largest distance from the interval midpoints %s)' % (sum(x.inside(dyadic(*y, 1600)) for x, y in zip(U, Q)), len(U), small(biggest([x-dyadic(*y, 1600).mid() for x, y in zip(U, Q)]))); fl = lambda M: [x for r in M for x in pad(r)]
        print("   my balls inside the authors' intervals: marks", cmp(marks, mj), '; A, seed and endpoint', cmp(fl(P.A[:14]), [e for r in L[:14] for e in r]), '; A', cmp(fl(P.A), [e for r in L for e in r]), '; dense rows', cmp(fl(B), [e for r in Bj for e in r]))
