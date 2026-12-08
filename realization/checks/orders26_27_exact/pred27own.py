"""Order 27, first part: 42 stages, dense order 13, seven marks. 45 equations in 45 unknowns; no kernel is computed (the authors have 12 equations, then one for the fifth mark). Adapted from ../orders24_25_exact/pred25own.py.
Unknowns: nodes and free moments of the first seven new functionals (own normalization: zeros at selected monomials, one moment 1); nodes of the last four ordinary stages and the twelve coefficients of I_x, E_x in them; marks x1..x5.
Fixed (rational, from the stored file): the nodes of the new stages 1, 4, 5, 6, 8, 9, 11 and the marks x1, x3, x4, as in the authors' program.
Equations: f(J .) and f((t-y) .) are combinations of the available rows (32), I_x5 is available (1), and for the four rows of order 12 three tree conditions each: r(u_i u_j) = k_i k_j f(t^12), u_1 = A c^5, u_2 = A A c^4, k = 1/6, 1/30.
The functionals contain the authors' rational multiples of the older rows (DATA.json of dump.py): multiples of b C^i, i >= 1, change the new rows of A, though not the marks and the dense rows.
usage: pred27own.py MYSEED.json k12_B1.json DATA.json OUT.pkl AUTHORS_PREDICTOR.pkl BITS [controls]"""
import sys, json, pickle, os, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'orders20_23_exact'))
from ballc import *
from opening import pick
from seedown import forests
Fr = Fraction; DEG = 15; NS = 25; DEAD = list(range(1, 7)); ORD = [9, 10, 10, 11, 11, 11, 11, 12, 12, 12, 12]
def ld(t): return R(0) if R(t[0]).is0() and R(t[1]).is0() else blow(R(t[0]), R(t[1])*R('1.0001')+R('1e-690')*abs(R(t[0])))
def Ex(x): return pows(x, DEG-1)
def Ix(x): p = pows(x, DEG); return [p[i+1]/(i+1) for i in range(DEG)]
class Method:
    def __init__(s, seed, ids):
        A, b = seed; s.A = [list(r) for r in A]+[list(b)]; c = [sum(r, R(0)) for r in A]; c[0] = R(0); s.c = c+[R(1)]; assert [i for i, t in enumerate(b) if t.is0()] == DEAD; e = lambda i: [R(int(i == k)) for k in range(NS+1)]
        s.rows = [(99, [R(int(i == 0)) for i in range(DEG)], e(0)), (14, [R(1)]*DEG, e(NS))]+[(13-k, [R(Fr(1, i+k+1)) for i in range(DEG)], [R(0) if i in DEAD else t*c[i]**k for i, t in enumerate(b)]+[R(0)]) for k in range(14)]; s.ids = ids; s.n = 0; s.eq = []
    def old(s, o): return [f for q, f, r in s.rows if q >= o]
    def rowsfor(s, j, targets):
        use = [(f, r) for q, f, r in s.rows if q >= j]; m = len(use); M = [[f[i] for f, r in use] for i in range(j+1)]
        if s.n == len(s.ids): s.ids.append(sorted(pick(M, m)))
        I = s.ids[s.n]; s.n += 1; W = solve([M[i] for i in I], [[t[i] for t in targets] for i in I]); out = []
        for l, t in enumerate(targets): w = [q[l] for q in W]; s.eq += [dot(w, M[i])-t[i] for i in range(j+1) if i not in I]; out.append([dot([a for a, (f, r) in zip(w, use) if i < len(r)], [r[i] for f, r in use if i < len(r)]) for i in range(len(s.c))])
        return out
    def stage(s, o, y, f, mark=False):
        n = len(s.c); Q = s.rowsfor(o-1, [[f[i+1]/(i+1) for i in range(o)]]+([] if mark else [[f[i+1]-y*f[i] for i in range(o)]])); g = Q[0]; m = [R(0)]*n
        if not mark:
            for i in range(n):
                if i in DEAD: assert Q[1][i].is0(); continue
                m[i] = Q[1][i]/(y-s.c[i])
        z = f[0]+sum(m, R(0)); chk(z); s.A.append([(g[i]+dot([m[l] for l in range(i+1, n)], [s.A[l][i] for l in range(i+1, n)]) if i+1 < n else g[i])/z for i in range(n)]); s.c.append(y); r = [-t for t in m]+[z]; s.rows.append((o, f, r)); return r
NM = []; GA = []; PRE = []
def unpack(v):
    v = list(v); st = []
    for k in range(7): y = v.pop(0); st.append((y, [GA[k][i] if i in GA[k] else v.pop(0) for i in range(ORD[k]+1)]+[R(0)]*(DEG-ORD[k]-1)))
    assert len(v) == 21; return st, v[:4], v[4:16], v[16:]
def last(co, x, k):
    j = 10-k; a = {3: co[:6], 2: co[6:10], 1: co[10:], 0: []}[j]; return comb((R(1), Ix(x[j])), *zip(a, [q for t in x[:j] for q in (Ix(t), Ex(t))]))
def build(v, seed, ids, eps=None, finish=False):
    st, yl, co, x = unpack(v); S = Method(seed, ids); u1, u2, q4 = [], [], []; S.quad = []; S.new = []
    for k, o in enumerate(ORD):
        y, f = st[k] if k < 7 else (yl[k-7], comb((PRE[k][-1], last(co, x, k)))); old = S.old(o); assert len(old) == len(PRE[k])-1; f = comb((R(1), f), *zip(PRE[k], old)); f = f[:o+1]+[R(0)]*(DEG-o-1); r = S.stage(o, y, f); S.new.append(r)
        for s in range(len(u1), len(S.c)): q4.append(dot(S.A[s], [t**4 for t in S.c[:s]]) if s else R(0)); u1.append(dot(S.A[s], [t**5 for t in S.c[:s]]) if s else R(0)); u2.append(dot(S.A[s], q4[:s]) if s else R(0))
        if o == 12: S.quad += [dot(r, [a*b for a, b in zip(p, q)])*1-f[12]*w for p, q, w in ((u1, u1, Fr(1, 36)), (u1, u2, Fr(1, 180)), (u2, u2, Fr(1, 900)))]
    lin = len(S.eq)
    for m in x: S.stage(13, m, Ex(m), mark=True)
    S.extra = S.eq[lin:-1]; eq = S.eq[:lin]+[S.eq[-1]]+S.quad; S.u = u1, u2
    if eps: eq[eps[0]] = eq[eps[0]]-eps[1]
    return S if finish else eq
def dumpx(x): x = val(x); return x.mid().str(1250, radius=False), x.rad().mag().str(10, radius=False)
def loadx(t): m, r = R(t[0]), R(t[1]); return blow(m, r*R('1.0001')+R('1e-1240')*abs(m))
def alltrees(S, B_, marks, top, sample=None):
    """every forest with at most top vertices separately: dense rows and marks; a sample with top+1"""
    F = forests(top+(1 if sample else 0)); n = len(S.A); T = {}; res = []; P_ = {}; D6 = []
    for k in range(len(F)):
        w = R(0); bad = cnt = 0; fs = F[k] if k <= top else F[k][::len(F[k])//sample]
        for j, fo in enumerate(fs):
            if not fo: phi, ka = [R(1)]*n, R(1)
            else:
                p, q = T[fo[0]]; rest = fo[1:]
                if rest: s, t = P_[rest]; phi, ka = [a*b for a, b in zip(p, s)], q*t
                else: phi, ka = p, q
            P_[fo] = (phi, ka); u = [dot(r, phi[:len(r)]) if r else R(0) for r in S.A]; e = [dot(r, phi[:len(r)])/ka-int(i == k) for i, r in enumerate(B_)]+[u[i]/ka-x**(k+1)/(k+1) for x, i in marks]; w = biggest([w]+e); bad += not all(t.has0() for t in e); cnt += 1
            if k < top+1: T[(k+1, j)] = (u, ka/(k+1))
            if k == 6: D6.append([a-ka*b**6 for a, b in zip(phi, S.c)])
        res.append((cnt, w, bad))
    return res, D6
def defects(S, B_, marks, FO, two, full):
    """[N] relative defects of dense rows and marks: the 210 forests of two trees with 6 vertices; with full also all other forests with at most 12 vertices"""
    n = len(S.A); T = {}; P_ = {}; A = [[mid(t) for t in r] for r in S.A]; c = [mid(t) for t in S.c]; B_ = [[mid(t) for t in r] for r in B_]; a = b = R(0); tw = set(two); nb = 0
    for k in range(13 if full else 6):
        for j, fo in enumerate(FO[k]):
            if not fo: phi, ka = [R(1)]*n, R(1)
            else:
                p, q = T[fo[0]]; phi, ka = ([mid(x*y) for x, y in zip(p, P_[fo[1:]][0])], mid(q*P_[fo[1:]][1])) if fo[1:] else (p, q)
            P_[fo] = (phi, ka); u = [mid(dot(r, phi[:len(r)])) if r else R(0) for r in A]; T[(k+1, j)] = (u, mid(ka/(k+1)))
            if full and not (k == 12 and j in tw): b = biggest([b]+[dot(r, phi[:len(r)])/ka-int(i == k) for i, r in enumerate(B_)]+[u[i]/ka-c[i]**(k+1)/(k+1) for x, i in marks]); nb += 1
    for j in two:
        f, g = FO[12][j]; phi = [mid(x*y) for x, y in zip(T[f][0], T[g][0])]; ka = mid(T[f][1]*T[g][1]); a = biggest([a]+[dot(r, phi[:len(r)])/ka-int(i == 12) for i, r in enumerate(B_)]+[dot(A[i], phi[:i])/ka-c[i]**13/13 for x, i in marks])
    return 'the %d forests of two trees with 6 vertices: largest defect %s' % (len(two), small(a))+('; all other %d forests with at most 12 vertices: %s' % (nb, small(b)) if full else '')
if __name__ == '__main__':
    T0 = time.time(); setprec(int(sys.argv[6])); MA, Mb = json.load(open(sys.argv[1])); seed = [[ld(t) for t in r] for r in MA], [ld(t) for t in Mb]; src = json.load(open(sys.argv[2])); assert [s[0] for s in src['stages']] == ORD; x0 = list(map(R, src['marks'])); v = []; S0 = Method(seed, [])
    olds = [(q, f) for q, f, r in S0.rows]; au = json.load(open(sys.argv[3])); pos = 0; dims = {8: 1, 9: 3, 10: 5, 11: 7, 12: 9}
    for k, o in enumerate(ORD[:7]):
        f = list(map(R, src['stages'][k][2])); old = [q[:o+1] for p, q in olds if p >= o]; pre, piv, sc = au['gauges'][k]; sel, kp = au['decisions'][pos:pos+2]; free = [i for i in range(o+1) if i not in kp]; p = free[piv]; PRE.append(list(map(R, pre))+[R(1)]); GA.append({**{i: R(0) for i in sel}, p: R(sc)}); part = [mid(a-dot(PRE[k][:-1], [q[i] for q in old])) for i, a in enumerate(f)]; pos += 2+sum(1 for j in dims if j <= o and dims[j]); dims = {j: max(0, d-int(j <= o)) for j, d in dims.items()}
        v += [R(src['stages'][k][1])]+[part[i] for i in range(o+1) if i not in GA[k]]; NM += ['y%d' % (k+1)]+['f%d[%d]' % (k+1, i) for i in range(o+1) if i not in GA[k]]; olds.append((o, f+[R(0)]*(DEG-o-1)))
    co = []
    for k in range(7, 11):
        ref = list(map(R, src['stages'][k][2])); j = 10-k; old = [q[:13] for p, q in olds if p >= 12]; P_ = [Ix(x0[j])]+[q for t in x0[:j] for q in (Ix(t), Ex(t))]; M = [[q[i] for q in old+P_] for i in range(13)]; I = pick(M, len(old+P_)); w = solve1([M[i] for i in I], [ref[i] for i in I]); co += [t/w[len(old)] for t in w[len(old)+1:]]; olds.append((12, ref+[R(0)]*2)); PRE.append(list(map(R, au['gauges'][k])))
    v += [R(src['stages'][k][1]) for k in range(7, 11)]+co+x0; NM += ['y8', 'y9', 'y10', 'y11']+['co%d' % i for i in range(12)]+['x%d' % i for i in range(1, 6)]; FIX = 'y1 y4 y5 y6 y8 y9 y11 x1 x3 x4'.split(); assert sorted(au['fixed']) == sorted(FIX); fixed = {n: v[NM.index(n)] for n in FIX}; act = [i for i, n in enumerate(NM) if n not in fixed]; v = [mid(t) for t in v]; ids = []
    def expand(w): z = [fixed.get(n) for n in NM]; [z.__setitem__(i, t) for i, t in zip(act, w)]; return z
    def F(w, eps=None): return build(expand(w), seed, ids, eps)
    w = [v[i] for i in act]; f0 = F(w); print('   %d equations, %d unknowns; start: max|F| %s' % (len(f0), len(w), small(biggest(f0))), flush=True); assert len(f0) == len(w) == 45; nid = len(ids); w = newton(F, w, 5); dense = lambda S: [S.rowsfor(12, [[R(int(i == k)) for i in range(13)]])[0] for k in range(13)]; mk = lambda S: [(R(1), NS)]+[(S.c[37+i], 37+i) for i in range(5)]
    if sys.argv[7:] == ['controls']:
        eps = R('1e-40')
        def attempt(name, f):
            try: f(); print('   CONTROL', name, ': PASSED', flush=True)
            except ArithmeticError as e: print('   CONTROL', name, ': rejected,', e, flush=True)
        attempt('unchanged', lambda: krawczyk(F, w, '1e-100'))
        for i in (0, 10, 25, 44): attempt('center, unknown %s + 1e-40' % NM[act[i]], lambda: krawczyk(F, w[:i]+[w[i]+eps]+w[i+1:], '1e-100'))
        for i in (0, 10, 20, 31, 32, 33, 38, 44): attempt('1e-40 added to equation %d' % (i+1), lambda: krawczyk(lambda q: F(q, (i, eps)), w, '1e-100'))
        e2 = R('1e-20')
        FO = forests(12); two = [j for j, f in enumerate(FO[12]) if sorted(t[0] for t in f) == [6, 6]]; setprec(1000)
        for i in range(12):
            y = [mid(t) for t in newton(lambda q: F(q, (33+i, e2)), w, 7, log=lambda *a, **k: 0)]; S = build(expand(y), seed, ids, None, True); B_ = dense(S); wd = [biggest([dot(r, u[:len(r)])-(u[-1] if a == k else 0) for a, r in enumerate(B_) for u in V]) for k, (V, hi, lo) in enumerate(spans(S.A, 12, -500, True))]; r = defects(S, B_, mk(S), FO, two, full=i in (0, 11))
            print('   CONTROL condition %s of stage %d = 1e-20, other 44 equations solved again: words of length <= 12: %s; %s' % (('r u1 u1', 'r u1 u2', 'r u2 u2')[i % 3], 34+i//3, small(biggest(wd)), r), flush=True)
        sys.exit()
    krawczyk(F, w, '1e-100'); V = krawczyk(F, w, '1e-200'); assert len(ids) == nid; S = build(expand(V), seed, ids, finish=True); B_ = dense(S); x = expand(V)[-5:]; n = len(S.c); c = S.c; print('   I_x1..I_x4 available (%d further balls): all contain 0: %s, <= %s' % (len(S.extra), all(t.has0() for t in S.extra), small(biggest(S.extra))))
    eqn = [(i+1, k+1) for i in range(n) for k in range(i) if (c[i]-c[k]).has0()]; ms = [R(0), R(1)]+x; print('   stages %d; thirteen independent rows of order >= 12 on P_12; marks %s; equal nodes %s; smallest other distance %s; smallest distance of two marks %s; smallest |z| %s; max|a| %s; largest radius %s' % (n, ' '.join(t.str(20) for t in x), eqn, small(least([c[i]-c[k] for i in range(n) for k in range(i) if (i+1, k+1) not in eqn])), small(least([ms[i]-ms[k] for i in range(7) for k in range(i)])), small(least([r[-1] for r in S.new])), small(biggest([t for r in S.A for t in r])), small(biggest([t.rad() for r in S.A+B_ for t in r]))))
    pickle.dump([[[dumpx(t) for t in r] for r in M] for M in (S.A, B_, [x])], open(sys.argv[4], 'wb')); au = [[[loadx(t) for t in r] for r in M] for M in pickle.load(open(sys.argv[5], 'rb'))]
    def cmp(U, Q): U = [list(r)+[R(0)]*(len(q)-len(r)) for r, q in zip(U, Q)]; P_ = [(s, t) for r, q in zip(U, Q) for s, t in zip(r, q)]; return '%d of %d inside, %d disjoint, largest distance of the midpoints %s' % (sum(s.inside(t) or (s-t).is0() for s, t in P_), len(P_), sum(not (s-t).has0() for s, t in P_), small(biggest([mid(s)-mid(t) for s, t in P_])))
    print("   my balls against the authors' balls: marks", cmp([x], au[2]), '; A', cmp(S.A, au[0]), '; dense rows', cmp(B_, au[1]), '(time %.0f s)' % (time.time()-T0), flush=True)
    live = [i for i in range(n) if i not in DEAD]; t1 = [a-b**6/6 for a, b in zip(S.u[0], c)]; t2 = [a-b**6/30 for a, b in zip(S.u[1], c)]; setprec(2000); res, D6 = alltrees(S, B_, mk(S), 12, 600); ok = True; w = R(0); I = (7, 8)
    for q in D6: a = solve1([[t1[i], t2[i]] for i in I], [q[i] for i in I]); z = [q[i]-a[0]*t1[i]-a[1]*t2[i] for i in live if i < 37]; ok &= all(t.has0() for t in z); w = biggest([w]+z)
    print('   defects of all %d forests with 6 vertices on the live stages 1 to 37 in the span of two profiles: %s, <= %s' % (len(D6), ok, small(w))); P2 = [[a*b for a, b in zip(p, q)] for p, q in ((t1, t1), (t1, t2), (t2, t2))]
    for o, r in zip(ORD, S.new): print('   row of order %2d: r t1, r t2: %s %s; r t1 t1, r t1 t2, r t2 t2: %s' % (o, small(dot(r, t1[:len(r)])), small(dot(r, t2[:len(r)])), ' '.join(small(dot(r, p[:len(r)])) for p in P2)))
    print('   every rooted forest separately [I]; residuals of the 13 coefficient rows and of the six marks, divided by kappa (with 13 vertices: a sample):')
    for k, (m, a, bad) in enumerate(res): print('     %2d vertices: %5d forests, largest bound %s, forests with a ball that excludes 0: %d' % (k, m, small(a), bad))
    print('   time %.0f s' % (time.time()-T0))
