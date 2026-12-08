"""Order 25, first part: 35 stages, dense order 12, six marks. 101 equations in 101 unknowns; no kernel is computed and nothing is eliminated (the authors have 13 equations).
Unknowns: all moments of the first eight new functionals and their nodes; nodes of the last three ordinary stages and the six coefficients of I_x1, E_x1, I_x2, E_x2 in them; marks x1..x4. Six numbers are fixed rationals.
Equations: for every new stage, the functionals f(J .) and f((t-y) .) are combinations of the available rows (the weights come from a fixed set of monomials, the other monomials are the equations);
normalizations; I_x4 is a combination of the available rows; 13 conditions for trees: r (Ac^4)^2 = f(t^10)/25 (orders 10, 11), r (Ac^4)(Ac^5) = f(t^11)/30 (order 11).
usage: pred25own.py SEED.json k11_C1b.json GAUGES.json OUT.pkl AUTHORS_PREDICTOR.pkl BITS [controls]"""
import sys, json, pickle, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'orders20_23_exact'))
from ballc import *
from opening import pick
Fr = Fraction; DEG = 15
def load_seed(fn): am, bm = json.load(open(fn)); g = lambda e: R(0) if e == [0, 0] else dyadic(*e, 1600); return [[g(e) for e in r][:i] for i, r in enumerate(am)], [g(e) for e in bm]
def Ex(x): return pows(x, DEG-1)
def Ix(x): p = pows(x, DEG); return [p[i+1]/(i+1) for i in range(DEG)]
class Method:
    """tableau with rows (order, functional, row). ids: the sets of monomials, chosen once at the starting point and then kept"""
    def __init__(s, seed, ids):
        A, b = seed; s.A = [list(r) for r in A]+[list(b)]; c = [sum(r, R(0)) for r in A]; c[0] = R(0); s.c = c+[R(1)]; s.dead = [i for i, t in enumerate(b) if t.is0()]; assert s.dead == [1, 2, 3, 5]; e = lambda i: [R(int(i == k)) for k in range(20)]
        s.rows = [(99, [R(int(i == 0)) for i in range(DEG)], e(0)), (12, [R(1)]*DEG, e(19))]+[(11-k, [R(Fr(1, i+k+1)) for i in range(DEG)], [R(0) if i in s.dead else t*c[i]**k for i, t in enumerate(b)]+[R(0)]) for k in range(12)]; s.ids = ids; s.n = 0; s.eq = []
    def old(s, o): return [f for q, f, r in s.rows if q >= o]
    def rowsfor(s, j, targets):
        use = [(f, r) for q, f, r in s.rows if q >= j]; m = len(use); M = [[f[i] for f, r in use] for i in range(j+1)]
        if s.n == len(s.ids): s.ids.append(sorted(pick(M, m)))
        I = s.ids[s.n]; s.n += 1; W = solve([M[i] for i in I], [[t[i] for t in targets] for i in I]); out = []
        for l, t in enumerate(targets): w = [q[l] for q in W]; s.eq += [dot(w, M[i])-t[i] for i in range(j+1) if i not in I]; out.append([dot([a for a, (f, r) in zip(w, use) if i < len(r)], [r[i] for f, r in use if i < len(r)]) for i in range(len(s.c))])
        return out
    def stage(s, o, y, f, mark=False):
        n = len(s.c); tg = [[f[i+1]/(i+1) for i in range(o)]]+([] if mark else [[f[i+1]-y*f[i] for i in range(o)]]); Q = s.rowsfor(o-1, tg); g = Q[0]; m = [R(0)]*n
        if not mark:
            for i in range(n):
                if i in s.dead: assert Q[1][i].is0(); continue
                m[i] = Q[1][i]/(y-s.c[i])
        z = f[0]+sum(m, R(0)); chk(z); s.A.append([(g[i]+dot([m[l] for l in range(i+1, n)], [s.A[l][i] for l in range(i+1, n)]))/z for i in range(n)]); s.c.append(y); r = [-t for t in m]+[z]; s.rows.append((o, f, r)); return r
NM = []
def unpack(v):
    v = list(v); st = []
    for k in range(8): st.append((v[0], v[1:ORD[k]+2])); v = v[ORD[k]+2:]
    y, co, x = v[:3], v[3:9], v[9:13]; assert len(v) == 13; return st, y, co, x
def build(v, seed, ids, eps=None, finish=False):
    st, yl, co, x = unpack(v); S = Method(seed, ids); eq = []; c4, c5 = [], []; S.quad = []
    for k in range(11):
        o = ORD[k]; old = S.old(o)
        if k < 8:
            y, f = st[k]; (pre, piv, sc), sel, free = GA[k]; base = [dot(pre, [q[i] for q in old]) for i in range(o+1)]; assert len(pre) == len(old) == len(sel); eq += [f[i]-base[i] for i in sel]+[f[free[piv]]-base[free[piv]]-sc]; ff = f+[R(0)]*(DEG-len(f))
        else:
            y = yl[k-8]; j = 10-k; a = co[:4] if k == 8 else co[4:] if k == 9 else []; P_ = [q for t in x[:j] for q in (Ix(t), Ex(t))]; T = comb((R(1), Ix(x[j])), *zip(a, P_)); g = GA[k]; assert len(g) == len(old)+1; ff = comb(*zip(g, old+[T]))[:o+1]+[R(0)]*(DEG-o-1)
        r = S.stage(o, y, ff)
        for s in range(len(c4), len(S.c)): c4.append(dot(S.A[s], [t**4 for t in S.c[:s]])); c5.append(dot(S.A[s], [t**5 for t in S.c[:s]]))
        if o >= 10: S.quad.append(dot(r, [t*t for t in c4])-ff[10]/25)
        if o == 11: S.quad.append(dot(r, [t*u for t, u in zip(c4, c5)])-ff[11]/30)
    lin = len(S.eq)
    for l, m in enumerate(x): S.stage(12, m, Ex(m), mark=True)
    extra = S.eq[lin:]; S.extra = extra[:-1]; eq += S.eq[:lin]+[extra[-1]]+S.quad
    if eps: eq[eps[0]] = eq[eps[0]]-eps[1]
    return S if finish else eq
def dumpx(x): x = val(x); return x.mid().str(1250, radius=False), x.rad().mag().str(10, radius=False)
def loadx(t): m, r = R(t[0]), R(t[1]); return blow(m, r*R('1.0001')+R('1e-1240')*abs(m))
def forests(top):
    """all rooted forests with at most top vertices, as multisets of trees; tree = index of the forest below its root. Returns for every k the list of forests (tuples of (size, index) of trees, not increasing)"""
    F = [[()]]
    for k in range(1, top+1):
        # trees with i vertices: F[i-1]. Forest = largest tree first
        out = []
        def rec(left, big, acc):
            if left == 0: out.append(tuple(acc)); return
            for i in range(min(left, big[0]), 0, -1):
                for j in range(len(F[i-1]) if i < big[0] else min(len(F[i-1]), big[1]+1)): rec(left-i, (i, j), acc+[(i, j)])
        rec(k, (k, 10**9), []); F.append(out)
    return F
def alltrees(S, B_, marks, top, quiet=False):
    """every forest separately: stage vector phi and kappa (phi = kappa c^k for exact stages). Returns for each k the number of forests, the largest defect of the dense rows and marks, whether all balls contain 0"""
    F = forests(top); n = len(S.A); T = {}; res = []; vec = []
    for k in range(top+1):
        wd = wm = R(0); ok = True; V = []; bad = 0
        for j, fo in enumerate(F[k]):
            phi, ka = [R(1)]*n, R(1)
            for t in fo: p, q = T[t]; phi = [a*b for a, b in zip(phi, p)]; ka = ka*q
            D_ = [dot(r, phi[:len(r)])-(ka if i == k else 0) for i, r in enumerate(B_)]; u = [dot(r, phi[:len(r)]) if r else R(0) for r in S.A]; M_ = [u[i]-ka*x**(k+1)/(k+1) for x, i in marks]; wd = biggest([wd]+D_); wm = biggest([wm]+M_); z = all(t.has0() for t in D_+M_); ok &= z; bad += not z; V.append((phi, ka)); T[(k+1, j)] = (u, ka/(k+1))
        res.append((len(F[k]), wd, wm, bad)); vec.append(V)
    return res, vec
if __name__ == '__main__':
    setprec(int(sys.argv[6])); seed = load_seed(sys.argv[1]); src = json.load(open(sys.argv[2])); G = json.load(open(sys.argv[3])); ORD = [s[0] for s in src['stages']]; assert ORD == [8, 9, 9, 10, 10, 10, 11, 11, 11, 11, 11]
    # free numbers: normalizations (selected monomials, weights on the older rows, one free coordinate)
    GA, p, dims = [], 0, {7: 1, 8: 3, 9: 5, 10: 7, 11: 9}
    for k, o in enumerate(ORD):
        if k < 8: a, piv, sc = G['gauges'][k]; sel, kp = G['decisions'][p:p+2]; free = [i for i in range(o+1) if i not in kp]; GA.append(((list(map(R, a)), piv, R(sc)), sel, free)); p += 2
        else: GA.append(list(map(R, G['gauges'][k])))
        for j in dims:
            if j <= o and dims[j]: dims[j] -= 1; p += 1
    x0 = list(map(R, src['marks'])); v = []
    for k in range(8): v += [R(src['stages'][k][1])]+list(map(R, src['stages'][k][2])); NM += ['y%d' % (k+1)]+['f%d[%d]' % (k+1, i) for i in range(ORD[k]+1)]
    M0 = Method(seed, []); oldf = [f for q, f, r in M0.rows if q >= 11]+[list(map(R, src['stages'][k][2])) for k in (6, 7)]; co = []
    for k in (8, 9):
        ref = list(map(R, src['stages'][k][2])); j = 10-k; P_ = [q for t in x0[:j] for q in (Ix(t), Ex(t))]; g = GA[k]; T = [(ref[i]-dot(g[:-1], [q[i] for q in oldf]))/g[-1]-Ix(x0[j])[i] for i in range(12)]; M = [[q[i] for q in P_] for i in range(12)]; I = pick(M, 2*j); co += solve1([M[i] for i in I], [T[i] for i in I]); oldf.append(ref)
    v += [R(src['stages'][k][1]) for k in (8, 9, 10)]+co+x0; NM += ['y9', 'y10', 'y11', 'a1', 'b1', 'a2', 'b2', "a1'", "b1'", 'x1', 'x2', 'x3', 'x4']; v = [mid(t) for t in v]; assert len(v) == 107 == len(NM)
    fixed = {n: R(G['init'][i]) for i, n in {1: 'y2', 7: 'y6', 11: 'y8', 14: 'x2', 15: 'x3', 17: 'y10'}.items()}; assert sorted(G['active']+[1, 7, 11, 14, 15, 17]) == list(range(19)); act = [i for i, n in enumerate(NM) if n not in fixed]; ids = []
    def expand(w, w0=None): z = [fixed.get(n) for n in NM]; [z.__setitem__(i, t) for i, t in zip(act, w)]; return z
    def F(w, eps=None): return build(expand(w), seed, ids, eps)
    w = [v[i] for i in act]; f0 = F(w); print('   %d equations, %d unknowns; start: max|F| %s; fixed numbers: %s' % (len(f0), len(w), small(biggest(f0)), ' '.join(fixed)), flush=True); nid = len(ids); w = newton(F, w, 3)
    dense = lambda S: [S.rowsfor(11, [[R(int(i == k)) for i in range(12)]])[0] for k in range(12)]
    mk = lambda S: [(R(1), 19)]+[(S.c[31+i], 31+i) for i in range(4)]
    if sys.argv[7:] == ['controls']:
        eps = R('1e-40')
        def attempt(name, f):
            try: f(); print('   CONTROL', name, ': PASSED')
            except ArithmeticError as e: print('   CONTROL', name, ': rejected,', e)
        attempt('unchanged', lambda: krawczyk(F, w, '1e-100'))
        for i in (0, 30, 60, 90, 100): attempt('center, unknown %s + 1e-40' % NM[act[i]], lambda: krawczyk(F, w[:i]+[w[i]+eps]+w[i+1:], '1e-100'))
        for i in (0, 20, 50, 87, 88, 90, 92, 100): attempt('1e-40 added to equation %d' % (i+1), lambda: krawczyk(lambda q: F(q, (i, eps)), w, '1e-100'))
        lab = ['r t^2, stage %d' % i for i in (24, 25, 26)]+[s % i for i in range(27, 32) for s in ('r t^2, stage %d', 'r t t6, stage %d')]; e2 = R('1e-20')
        for i in range(13):
            y = newton(lambda q: F(q, (88+i, e2)), w, 9, log=lambda *a, **k: 0); y = [mid(t) for t in y]; S = build(expand(y), seed, ids, (88+i, e2), True); B_ = dense(S); ss = spans(S.A, 11, -500, True); wd = [biggest([dot(r, u[:len(r)])-(u[-1] if a == k else 0) for a, r in enumerate(B_) for u in V]) for k, (V, hi, lo) in enumerate(ss)]; tr = alltrees(S, B_, mk(S), 11)[0]
            print('   CONTROL %s = 1e-20, other 100 equations solved again: words of length <= 11: %s; forests with <= 9, 10, 11 vertices: %s %s %s' % (lab[i], small(biggest(wd)), small(biggest([t for a in tr[:10] for t in a[1:3]])), *[small(biggest(a[1:3])) for a in tr[10:12]]), flush=True)
        sys.exit()
    krawczyk(F, w, '1e-90'); V = krawczyk(F, w, '1e-185'); assert len(ids) == nid; Z = expand(V); S = build(Z, seed, ids, finish=True); B_ = dense(S); print('   the sets of monomials were fixed at the first evaluation and are the same in all others:', len(ids) == nid+12 or len(ids)); st, yl, co, x = unpack(Z)
    print('   conditions that follow from the equations (I_x1, I_x2, I_x3 available; %d balls): all contain 0: %s, <= %s' % (len(S.extra), all(t.has0() for t in S.extra), small(biggest(S.extra))))
    print('   twelve independent rows of order >= 11 on P_11; marks:', *[t.str(25) for t in x], '; largest radius of a coefficient', small(biggest([t.rad() for r in S.A+B_ for t in r])))
    c = S.c; n = len(c); eq = [(i+1, k+1) for i in range(n) for k in range(i) if (c[i]-c[k]).has0()]; ms = [R(0), R(1)]+x; print('   stages %d; nodes not certified different: %s; smallest other distance %s; smallest distance of two marks %s; max|a| %s; smallest |z| %s' % (n, eq, small(least([c[i]-c[k] for i in range(n) for k in range(i) if (i+1, k+1) not in eq])), small(least([ms[i]-ms[k] for i in range(6) for k in range(i)])), small(biggest([t for r in S.A for t in r])), small(least([r[-1] for o, f, r in S.rows[14:]]))))
    pickle.dump([[[dumpx(t) for t in r] for r in M] for M in (S.A, B_, [x])], open(sys.argv[4], 'wb')); au = [[[loadx(t) for t in r] for r in M] for M in pickle.load(open(sys.argv[5], 'rb'))]
    def cmp(U, Q): U = [list(r)+[R(0)]*(len(q)-len(r)) for r, q in zip(U, Q)]; P_ = [(s, t) for r, q in zip(U, Q) for s, t in zip(r, q)]; return '%d of %d inside, %d disjoint, largest distance of the midpoints %s' % (sum(s.inside(t) for s, t in P_), len(P_), sum(not (s-t).has0() for s, t in P_), small(biggest([mid(s)-mid(t) for s, t in P_])))
    print("   my balls against the authors' balls: marks", cmp([x], au[2]), '; A', cmp(S.A, au[0]), '; dense rows', cmp(B_, au[1]))
    # profiles
    res, vec = alltrees(S, B_, mk(S), 12); live = [i for i in range(n) if i not in S.dead]; new = [i for i in live if i >= 20]; t5 = [dot(r, [q**4 for q in c[:len(r)]])-y**5/5 if r else R(0) for r, y in zip(S.A, c)]; t6 = [dot(r, [q**5 for q in c[:len(r)]])-y**6/6 if r else R(0) for r, y in zip(S.A, c)]; ct = [a*b for a, b in zip(c, t5)]
    for k in range(1, 7):
        df = [[p-ka*c[i]**k for i, p in enumerate(phi)] for phi, ka in vec[k]]; bas = {5: [t5], 6: [t5, ct, t6]}.get(k, []); I = [4, 6, 7][:len(bas)]; worst = R(0); ok = True
        for q in df: a = solve1([[b[i] for b in bas] for i in I], [q[i] for i in I]) if bas else []; z = [q[i]-dot(a, [b[i] for b in bas]) for i in live]; ok &= all(u.has0() for u in z); worst = biggest([worst]+z)
        print('   defects of all %d forests with %d vertices on the 31 live stages (seed, endpoint, new): in the span of %s: %s, <= %s' % (len(df), k, {0: '0', 1: 't', 3: 't, ct, t6'}[len(bas)], ok, small(worst)))
    t2 = [a*a for a in t5]; t56 = [a*b for a, b in zip(t5, t6)]
    for o, f, r in S.rows[14:25]: print('   row of order %2d: r t, r ct, r t6, r t^2, r c t^2, r t t6: ' % o, *[small(dot(r, p[:len(r)])) for p in (t5, ct, t6, t2, [a*b for a, b in zip(c, t2)], t56)])
    print('   every rooted forest separately [I]:')
    for k, (m, a, b, bad) in enumerate(res): print('     %2d vertices: %5d forests, dense rows %s, marks %s, forests with a ball that excludes 0: %d' % (k, m, small(a), small(b), bad))
