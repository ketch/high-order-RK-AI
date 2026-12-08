"""Order 23, first part: 30 stages, dense order 11, six marks, at the second line of q10B_sc.jsonl. The equations and functions are those of ../order22_exact/p22.py (17 equations in 17 unknowns,
no elimination of the kernels, no choice of pivot columns), here with the arithmetic of ballc.py; the test and the main program are new. The seed is the enclosure written by seed22.py (checked there).
usage: p23.py SEED22.json q10B_sc.jsonl LINE OUT.pkl BITS top|moments [BLOCKS.json | controls]"""
import sys, pickle, random
from opening import *
NM = 's h eta x1 x2 x3 y1 y2 y3 a1 a2 g1 g2 g3 g4 alpha beta'.split()
def load_seed(fn):
    am, bm = json.load(open(fn)); g = lambda e: R(0) if e == [0, 0] else dyadic(*e, 1600); return [[g(e) for e in r][:i] for i, r in enumerate(am)], [g(e) for e in bm]
# q = t(1-t) L'(t), L = shifted Legendre polynomial of degree 6: q(0) = q(1) = 0, q orthogonal to P_4; it spans U(7)
Lg = [Fr((-1)**(6+k)*factorial(6+k), factorial(k)**2*factorial(6-k)) for k in range(7)]; dL = [k*Lg[k] for k in range(1, 7)]; q_ = [Fr(0)]*8
for i, c in enumerate(dL): q_[i+1] += c; q_[i+2] -= c
assert sum(q_) == 0 and q_[0] == 0 and all(sum(c*Fr(1, i+k+1) for i, c in enumerate(q_)) == 0 for k in range(5)) and sum(c*Fr(1, i+6) for i, c in enumerate(q_)) != 0
q = [R(c) for c in q_]; DEG = 14; MODE = 'top'; LINE = 1
def proj(j, m): g = random.Random(1000*j+m); return [[g.randint(-9, 9) for _ in range(m)] for _ in range(j+1)]
class Sys:
    def __init__(s, A, b):
        c = [sum(r, R(0)) for r in A]; c[0] = R(0); s.A = [list(r) for r in A]+[list(b)]; s.c = c+[R(1)]; u = lambda i: [R(int(i == k)) for k in range(20)]
        s.rows = [(99, [R(int(i == 0)) for i in range(DEG)], u(0)), (12, [R(1)]*DEG, u(19))]+[(11-k, [R(Fr(1, i+k+1)) for i in range(DEG)], [x*pows(y, k)[k] if not x.is0() else x for x, y in zip(b, c)]+[R(0)]) for k in range(12)]
    def row(s, j, target):
        use = [(f, r) for o, f, r in s.rows if o >= j]; m = len(use); N = proj(j, m); P = lambda f: [dot([N[k][l] for k in range(j+1)], f[:j+1]) for l in range(m)]; F_ = [P(f) for f, r in use]; w = [x[0] for x in solve([[F_[a][l] for a in range(m)] for l in range(m)], [[x] for x in P(target)])]
        return [dot([a for a, (f, r) in zip(w, use) if i < len(r)], [r[i] for f, r in use if i < len(r)]) for i in range(len(s.c))]
    def stage(s, o, x, f, same=None, mark=False):
        n = len(s.c); g = s.row(o-1, [f[i+1]*R(Fr(1, i+1)) for i in range(o)]); m = [R(0)]*n
        if not mark:
            e = s.row(o-1, [f[i+1]-x*f[i] for i in range(o)]); s.last = e
            for i in range(n):
                if i == same or (not False and e[i].is0()) or (i < 19 and s.dead[i]): continue
                m[i] = e[i]/(x-s.c[i])
        z = f[0]+sum(m, R(0)); chk(z); s.z = z; s.A.append([(g[i]+dot(m, [r[i] if i < len(r) else 0 for r in s.A]))/z for i in range(n)]); s.c.append(x); r = [-a for a in m]+[z]; s.rows.append((o, f, r)); return r
def dual(pol, vals, deg):
    """functional on P_deg with the given values, supported on the len(pol) highest monomials"""
    n = len(pol); K = range(deg+1-n, deg+1)
    if MODE == 'moments':
        mo = [R(Fr(6, 5)**(k+1)/(k+1)) for k in range(25)]; G = [[dot(p, mo[k:k+len(p)]) for k in range(deg+1)] for p in pol]; w = solve([[dot(p, g[:len(p)]) for g in G] for p in pol], [[v] for v in vals]); return [dot([x[0] for x in w], [g[k] for g in G]) for k in range(deg+1)]
    w = solve([[p[k] if k < len(p) else 0 for k in K] for p in pol], [[v] for v in vals]); return [R(0)]*(deg+1-n)+[x[0] for x in w]
def E_(x): return pows(x, DEG-1)
def I_(x): p = pows(x, DEG); return [p[i+1]*R(Fr(1, i+1)) for i in range(DEG)]
def spaces(v):
    s, h, eta = v[:3]; al, be = v[15:17]; Q = comb((R(1), shift(q)), (-s, q)); Jq = J(q); A0 = J(Q); A1 = comb((R(1), shift(Q)), (-h, Q)); A2 = comb((R(1), J(Jq)), (-eta, Q)); w = comb((al, A1), (R(1), A2)); u = comb((R(1), A0), (be, w)); return Q, Jq, A0, A1, A2, w, u
def functionals(v):
    x1, x2, x3 = v[3:6]; a1, a2, g1, g2, g3, g4 = v[9:15]
    return comb((R(1), I_(x3)), (g1, I_(x1)), (g2, E_(x1)), (g3, I_(x2)), (g4, E_(x2))), comb((R(1), I_(x2)), (a1, I_(x1)), (a2, E_(x1))), I_(x1)
def prepare(v, seed, dead):
    s, h, eta = v[:3]; y1, y2, y3 = v[6:9]; Q, Jq, A0, A1, A2, w, u = spaces(v); S = Sys(*seed); S.dead = dead; T = functionals(v); five = [Q, Jq, J(Jq), J(Q), shift(Q)]
    S.stage(8, s, dual([Jq, Q, q], [0, 0, 1], 8)); S.stage(9, s, dual(five, [0, 1, 0, 0, 0], 9), same=20); S.same = S.last[20]; S.stage(9, h, dual(five, [1, 0, eta, 0, h], 9)); S.T = [S.stage(10, y, f) for y, f in zip((y1, y2, y3), T)]; return S, T
def quad(S, T):
    d = [dot(r, [pows(x, 4)[4] for x in S.c[:len(r)]]) for r in S.A]; d2 = [x*x for x in d]; return [dot(r, d2)-f[10]*R(Fr(1, 25)) for r, f in zip(S.T, T)]
def linear(v):
    y1, y2, y3 = v[6:9]; T1, T2, T3 = functionals(v); Q, Jq, A0, A1, A2, w, u = spaces(v); sh = lambda f, y: comb((R(1), shift(f)), (-y, f))
    return [ap(T1, f) for f in (A0, J(A0), shift(A0), w, J(A2), sh(A1, y1), sh(A2, y1))]+[ap(T2, f) for f in (J(A0), sh(A0, y2), J(w), sh(w, y2), u)]+[ap(T3, f) for f in (J(u), sh(u, y3))]
def system(v, seed, dead): S, T = prepare(v, seed, dead); return linear(v)+quad(S, T)
def start(fn):
    v = [R(Fr(x)) for x in map(str, json.loads(open(fn).read().splitlines()[LINE], parse_float=str)['v'])]; v = v[:8]+[R(0)]+v[8:]+[R(0), R(0)]; T = functionals(v); Q, Jq, A0, A1, A2, w, u = spaces(v); v[15] = -ap(T[0], A2)/ap(T[0], A1)
    w = spaces(v)[5]; v[16] = -ap(T[1], A0)/ap(T[1], w); u = spaces(v)[6]; v[8] = ap(T[2], shift(u))/ap(T[2], u); return v
def finish(V, seed, dead, log=print):
    """the rest of the predictor for an enclosed zero V; every division and every solve certifies a nonzero number or a regular matrix"""
    S, T = prepare(V, seed, dead); Q, Jq, A0, A1, A2, w, u = spaces(V); nz = {'T1(A1)': ap(T[0], A1), 'T2(w)': ap(T[1], w), 'T3(u)': ap(T[2], u), 'y1-h': V[6]-V[1], 'S(q) row entry': S.rows[14][2][20]}
    for k, t in nz.items(): chk(t); log('     nonzero: %-15s %s' % (k, t.str(8)))
    x1, x2, x3 = V[3:6]; W = prod([R(0), R(0), R(1)], lin(R(1)), lin(R(1)), *[lin(x) for x in (x1, x2, x3) for _ in (0, 1)]); m = lambda k: dot(W, [Fr(1, i+k+1) for i in range(len(W))]); x4 = m(1)/m(0); marks = [x1, x2, x3, x4]
    for x in marks: S.stage(11, x, E_(x), mark=True)
    B_ = [S.row(10, [R(int(i == k)) for i in range(11)]) for k in range(11)]; return S, B_, marks
def dumpx(x): x = val(x); return x.mid().str(1250, radius=False), x.rad().mag().str(10, radius=False)
def test(S, B_, marks, words=False, top=12):
    """[N] defects of the dense rows and of the marks on all forests (or all words) with k = 0..top-1 vertices, by spans"""
    n = len(S.A); out = []; mk = [(R(1), 19)]+[(x, 26+i) for i, x in enumerate(marks)]
    for k, (V, hi, lo) in enumerate(spans(S.A, top-1, -500, words)): out.append((biggest([dot(r, v[:len(r)])-(v[-1] if i == k else 0) for i, r in enumerate(B_) for v in V]), biggest([dot(S.A[i], v[:len(S.A[i])])-v[-1]*x**(k+1)/(k+1) for x, i in mk for v in V]), len(V)))
    return out
if __name__ == '__main__':
    setprec(int(sys.argv[5])); MODE = sys.argv[6]; LINE = int(sys.argv[3])-1; assert MODE in ('top', 'moments'); seed = load_seed(sys.argv[1]); dead = [x.is0() for x in seed[1]]; print('   line %d; representative %s; seed: largest radius %s; weight exactly 0 at stages %s' % (LINE+1, MODE, small(biggest([x.rad() for r in seed[0]+[seed[1]] for x in r])), [i+1 for i in range(19) if dead[i]])); assert [i for i in range(19) if dead[i]] == [1, 2, 3, 5]
    F = lambda v: system(v, seed, dead); v = newton(F, start(sys.argv[2]), 7)
    if sys.argv[7:] == ['controls']:
        eps = R('1e-40')
        def attempt(name, f):
            try: f(); print('   CONTROL', name, ': PASSED')
            except ArithmeticError as e: print('   CONTROL', name, ': rejected,', e)
        attempt('unchanged', lambda: krawczyk(F, v, '1e-100'))
        for i in (0, 4, 16): attempt('center, unknown %s + 1e-40' % NM[i], lambda: krawczyk(F, v[:i]+[v[i]+eps]+v[i+1:], '1e-100'))
        for i in (0, 6, 8, 13, 14, 15, 16): attempt('1e-40 added to equation %d' % (i+1), lambda: krawczyk(lambda w: [t+eps if k == i else t for k, t in enumerate(F(w))], v, '1e-100'))
        for i in (14, 15, 16):
            G = lambda w: [t-R('1e-20') if k == i else t for k, t in enumerate(F(w))]; y = newton(G, v, 9, log=lambda *a, **k: 0); S, B_, marks = finish(y, seed, dead, log=lambda *a: 0); w, f = test(S, B_, marks, True, 11), test(S, B_, marks, False, 11); print('   CONTROL r t^2 = 1e-20 for T%d, other equations solved again: dense rows, words of length 9, 10: %s %s; forests with 9, 10 vertices: %s %s' % (i-13, *[small(x[0]) for x in (w[9], w[10], f[9], f[10])]), flush=True)
        sys.exit()
    krawczyk(F, v, '1e-100'); V = krawczyk(F, v, '1e-200')
    for n_, x in zip(NM, V): print('     %-6s %s' % (n_, x.str(30)))
    S, B_, marks = finish(V, seed, dead); print('   marks:', *[x.str(25) for x in marks], '; radius', small(biggest([x.rad() for x in marks]))); print('   entry of the multiplication row of T at S (0 by proof):', S.same.str(3)); c = S.c; n = len(c); eq = [(i+1, k+1) for i in range(n) for k in range(i) if (c[i]-c[k]).has0()]; ms = [R(0), R(1)]+marks
    print('   stages %d; nodes not certified different: %s; smallest other distance %s; smallest distance of two marks %s; max|a| %s; largest radius %s' % (n, eq, small(least([c[i]-c[k] for i in range(n) for k in range(i) if (i+1, k+1) not in eq])), small(least([ms[i]-ms[k] for i in range(6) for k in range(i)])), small(biggest([x for r in S.A for x in r])), small(biggest([x.rad() for r in S.A+B_ for x in r]))))
    t = [dot(r, [x**4 for x in c[:len(r)]])-y**5/5 if r else R(0) for r, y in zip(S.A, c)]; print('   r t^2 for T1, T2, T3:', *[dot(r, [x*x for x in t[:len(r)]]).str(3) for r in S.T], '; sum |r| t^2:', *[small(dot([abs(x) for x in r], [x*x for x in t[:len(r)]])) for r in S.T])
    pickle.dump([[[dumpx(x) for x in r] for r in M] for M in (S.A, B_, [marks])], open(sys.argv[4], 'wb')); print('   [N] all forests by spans:')
    for k, (x, y, m) in enumerate(test(S, B_, marks)): print('     %2d vertices: dimension %d, dense rows %s, marks %s' % (k, m, small(x), small(y)))
    if len(sys.argv) > 7:
        adj, L, Bj, mj = json.load(open(sys.argv[7])); pad = lambda r: list(r)+[R(0)]*(n-len(r)); cmp = lambda U, Q: '%d of %d (largest distance from the interval midpoints %s)' % (sum(x.inside(dyadic(*y, 1600)) for x, y in zip(U, Q)), len(U), small(biggest([x-dyadic(*y, 1600).mid() for x, y in zip(U, Q)]))); fl = lambda M: [x for r in M for x in pad(r)]
        print("   my balls inside the authors' intervals: marks", cmp(marks, mj), '; A', cmp(fl(S.A), [e for r in L for e in r]), '; dense rows', cmp(fl(B_), [e for r in Bj for e in r]))
