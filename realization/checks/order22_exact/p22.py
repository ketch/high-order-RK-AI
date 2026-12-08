"""Predictor: 30 stages, dense order 11, six marks (branch B). Own program, python-flint balls. 17 equations in 17 unknowns (no elimination of the kernels, no choice of pivot
columns: every predecessor row is found from a fixed integer projection of the moment equations). The nonlinear conditions are used in the form
r (A c^4)^2 = nu(t^10)/25 for the rows r of T1, T2, T3 (order conditions of one tree), with the full tableau, not with the recursion for the profile.
The functionals of S, T, H are determined by the conditions only modulo the functionals of the seed. Representative: "top" = supported on the highest monomials (own choice),
"moments" = density in the span of the test polynomials on [0,6/5] (the choice of predict22.py). Different representatives give different coefficients and the same nodes and weights.
usage: p22.py SEED.pkl q10B_sc.jsonl OUT.pkl BITS top|moments [BLOCKS.json]     BLOCKS.json: enclosures of the authors' program (ranks22.py), for comparison"""
import sys, json, pickle, random
from ball import *
from ball import D as Dual
Fr = Fraction
NM = 's h eta x1 x2 x3 y1 y2 y3 a1 a2 g1 g2 g3 g4 alpha beta'.split()
def load_seed(fn):
    M = [[arb(m)+arb(0, arb(r)) if r != '0' else arb(m) for m, r in q] for q in pickle.load(open(fn, 'rb'))]
    return M[:19], M[19]
# q = t(1-t) L'(t), L = shifted Legendre polynomial of degree 6: q(0) = q(1) = 0, q orthogonal to P_4; it spans U(7)
Lg = [Fr((-1)**(6+k)*factorial(6+k), factorial(k)**2*factorial(6-k)) for k in range(7)]; dL = [k*Lg[k] for k in range(1, 7)]; q_ = [Fr(0)]*8
for i, c in enumerate(dL): q_[i+1] += c; q_[i+2] -= c
assert sum(q_) == 0 and q_[0] == 0 and all(sum(c*Fr(1, i+k+1) for i, c in enumerate(q_)) == 0 for k in range(5)) and sum(c*Fr(1, i+6) for i, c in enumerate(q_)) != 0
q = [R(c) for c in q_]; DEG = 14; MODE = 'top'
def proj(j, m): g = random.Random(1000*j+m); return [[g.randint(-9, 9) for _ in range(m)] for _ in range(j+1)]
class Sys:
    def __init__(s, A, b):
        c = [sum(r, R(0)) for r in A]; c[0] = R(0); s.A = [list(r) for r in A]+[list(b)]; s.c = c+[R(1)]; u = lambda i: [R(int(i == k)) for k in range(20)]
        s.rows = [(99, [R(int(i == 0)) for i in range(DEG)], u(0)), (12, [R(1)]*DEG, u(19))]+[(11-k, [R(Fr(1, i+k+1)) for i in range(DEG)], [x*pows(y, k)[k] if not x.is_zero() else x for x, y in zip(b, c)]+[R(0)]) for k in range(12)]
    def row(s, j, target):
        use = [(f, r) for o, f, r in s.rows if o >= j]; m = len(use); N = proj(j, m); P = lambda f: [dot([N[k][l] for k in range(j+1)], f[:j+1]) for l in range(m)]; F_ = [P(f) for f, r in use]; w = [x[0] for x in solve([[F_[a][l] for a in range(m)] for l in range(m)], [[x] for x in P(target)])]
        return [dot([a for a, (f, r) in zip(w, use) if i < len(r)], [r[i] for f, r in use if i < len(r)]) for i in range(len(s.c))]
    def stage(s, o, x, f, same=None, mark=False):
        n = len(s.c); g = s.row(o-1, [f[i+1]*R(Fr(1, i+1)) for i in range(o)]); m = [R(0)]*n
        if not mark:
            e = s.row(o-1, [f[i+1]-x*f[i] for i in range(o)]); s.last = e
            for i in range(n):
                if i == same or (not isinstance(e[i], Dual) and e[i].is_zero()) or (i < 19 and s.dead[i]): continue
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
    v = [R(Fr(x)) for x in map(str, json.loads(open(fn).readline())['v'])]; v = v[:8]+[R(0)]+v[8:]+[R(0), R(0)]; T = functionals(v); Q, Jq, A0, A1, A2, w, u = spaces(v); v[15] = -ap(T[0], A2)/ap(T[0], A1)
    w = spaces(v)[5]; v[16] = -ap(T[1], A0)/ap(T[1], w); u = spaces(v)[6]; v[8] = ap(T[2], shift(u))/ap(T[2], u); return v
def finish(V, seed, dead, log=print):
    """the rest of the predictor for an enclosed zero V; every division and every solve certifies a nonzero number or a regular matrix"""
    S, T = prepare(V, seed, dead); Q, Jq, A0, A1, A2, w, u = spaces(V); nz = {'T1(A1)': ap(T[0], A1), 'T2(w)': ap(T[1], w), 'T3(u)': ap(T[2], u), 'y1-h': V[6]-V[1], 'S(q) row entry': S.rows[14][2][20]}
    for k, t in nz.items(): chk(t); log('     nonzero: %-15s %s' % (k, t.str(8)))
    x1, x2, x3 = V[3:6]; W = prod([R(0), R(0), R(1)], lin(R(1)), lin(R(1)), *[lin(x) for x in (x1, x2, x3) for _ in (0, 1)]); m = lambda k: dot(W, [Fr(1, i+k+1) for i in range(len(W))]); x4 = m(1)/m(0); marks = [x1, x2, x3, x4]
    for x in marks: S.stage(11, x, E_(x), mark=True)
    B_ = [S.row(10, [R(int(i == k)) for i in range(11)]) for k in range(11)]; return S, B_, marks
def test(S, B_, marks, tol, log=print, words=False, top=12):
    """[N] dense rows and marks on all forests (or words only) with up to 11 vertices, by spans. Returns the defect for each order"""
    import spans
    A = [[mid(x) for x in r]+[arb(0)]*(30-len(r)) for r in S.A]; Bm = [[mid(x) for x in r]+[arb(0)]*(30-len(r)) for r in B_]; AM = arb_mat(A); c = [sum(r, arb(0)).mid() for r in A]; out = {}; Sk = {0: [[arb(1)]*31]}; mk = [(arb(1), 19)]+[(mid(x), 26+i) for i, x in enumerate(marks)]
    for k in range(0, top):
        if k:
            X = spans.Span(tol); X.add([[x.mid() for x in r]+[(v[-1]/k).mid()] for r, v in zip(spans.apply(AM, Sk[k-1]), Sk[k-1])])
            if words: X.add([[(x*y).mid() for x, y in zip(c, v)]+[v[-1]] for v in Sk[k-1]])
            else:
                for j in range(1, k//2+1): X.add([[(x*y).mid() for x, y in zip(a, b)] for a in Sk[k-j] for b in Sk[j]])
            Sk[k] = X.B
        dd = max(abs(dot(r, v[:-1])-(v[-1] if i == k else 0)).mid() for i, r in enumerate(Bm) for v in Sk[k]); dm = max(abs(dot(A[i], v[:-1])-v[-1]*x**(k+1)/(k+1)).mid() for x, i in mk for v in Sk[k]); out[k+1] = (dd, dm); log('     order %2d: dimension %2d, dense rows %s, marks %s' % (k+1, len(Sk[k]), spans.small(dd), spans.small(dm)), flush=True)
    return out
if __name__ == '__main__':
    import spans
    small = spans.small; setprec(int(sys.argv[4])); MODE = sys.argv[5]; assert MODE in ('top', 'moments'); print('representative of the functionals of S, T, H:', MODE); seed = load_seed(sys.argv[1]); dead = [x.is_zero() for x in seed[1]]; print('seed: largest radius %s; stages with weight exactly 0: %s' % (max(x.rad() for r in seed[0]+[seed[1]] for x in r).str(3), [i+1 for i in range(19) if dead[i]])); assert [i for i in range(19) if dead[i]] == [1, 2, 3, 5]
    F = lambda v: system(v, seed, dead); v = start(sys.argv[2]); pr = lambda *a: print(*a, flush=True); v = newton(F, v, 9, log=pr); krawczyk(F, v, '1e-100', log=pr); V = krawczyk(F, v, '1e-400', log=pr)
    for n, x in zip(NM, V): print('     %-6s %s   radius %s' % (n, x.str(30, radius=False), x.rad().str(2, radius=False)))
    S, B_, marks = finish(V, seed, dead); print('   marks:', *[x.str(30) for x in marks], '; radii', *[x.rad().str(2, radius=False) for x in marks])
    print('   entry of the multiplication row of T at S (0 by proof):', S.same.str(3)); c = S.c; n = len(c); print('   stages', n, '; largest |a|', max(abs(x) for r in S.A for x in r).str(5), '; largest |entry of the dense rows|', max(abs(x) for r in B_ for x in r).str(5), '; largest radius', max(x.rad() for r in S.A+B_ for x in r).str(2))
    print('   nodes of stages 21 to 30:', *[x.str(10) for x in c[20:]]); eq = [(i+1, k+1) for i in range(n) for k in range(i) if (c[i]-c[k]).contains(0)]; print('   nodes not certified different:', eq, '; smallest other distance', min(abs(c[i]-c[k]) for i in range(n) for k in range(i) if (i+1, k+1) not in eq).str(5)); ms = [R(0), R(1)]+marks; print('   smallest distance of two marks', min(abs(ms[i]-ms[k]) for i in range(6) for k in range(i)).str(5))
    t = [dot(r, [x**4 for x in c])-y**5/5 for r, y in zip(S.A, c)]; print('   profile t = Ac^4 - c^5/5 at stages 20 to 30:', *[x.str(5) for x in t[19:]]); print('   r t^2 for T1, T2, T3:', *[dot(r, [x*x for x in t]).str(3) for r in S.T], '; sum |r| t^2:', *[dot([abs(x) for x in r], [x*x for x in t]).str(3) for r in S.T])
    pickle.dump([[[(x.mid().str(1250, radius=False), x.rad().upper().str(10, radius=False)) for x in r] for r in M] for M in (S.A, B_, [marks], [[x.mid() for x in v]])], open(sys.argv[3], 'wb'))
    print('   [N] all rooted trees (forests by spans):'); test(S, B_, marks, arb('1e-150'))
    if len(sys.argv) > 6:
        P2 = arb(2)**1600; dec = lambda e: (arb(e[0])/P2, arb(e[1])/P2); adj, L, Bj, mj = json.load(open(sys.argv[6])); cmp = lambda X, Y: (sum(bool(lo <= x and x <= hi) for x, (lo, hi) in zip(X, map(dec, Y))), len(X), small(max((abs(x-lo)/max(arb(1), abs(x))).mid() for x, (lo, hi) in zip(X, map(dec, Y)))))
        pad = lambda r: list(r)+[R(0)]*(30-len(r)); fl = lambda M: [x for r in M for x in pad(r)]; print('   authors\' intervals that contain my ball / number / largest scaled distance: marks', cmp(marks, mj), '; A', cmp(fl(S.A), [e for r in L for e in r]), '; first 20 rows of A', cmp(fl(S.A[:20]), [e for r in L[:20] for e in r]), '; dense rows', cmp(fl(B_), [e for r in Bj for e in r]))
