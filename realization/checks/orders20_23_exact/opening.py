"""Formulas for the opening shared by both second parts (unit s): v0, u = J^2 v0, b = g v0, L0, L1, L2, as in ../orders16_21_exact/CHECK.md; enclosure of the exact opening; own stages."""
import json
from ballc import *
Fr = Fraction; quint = [48, -346, 72, 723, -738, 216]
def root_k():
    F = lambda v: [ev([R(c) for c in quint], v[0])]; quiet = lambda *a, **k: 0; K = krawczyk(F, newton(F, [R('0.1493')], 11, log=quiet), '1e-600', log=quiet)[0]; assert K > R('0.149') and K < R('0.150'); return K
def coef(f, j): return f[j] if j < len(f) else R(0)
def polynomials(K):
    h = J(mul([R(0), R('1/2'), R('-3/2'), R(1)], lin(K))); e = (72*K**3-108*K**2+12*K+12)/(6*K**4-10*K**3+3*K**2); v0 = [R(0), R(1)]+[e*h[j]/(j-1) for j in range(2, 6)]
    om = J(v0); u = J(om); a = comb((R(1), shift(v0)), (R(-2), om)); Ls = [shift(a), a, u, shift(u), J(u)]; x = solve1([[coef(f, j) for f in Ls] for j in range(4, 9)], [-coef(shift(a, 2), j) for j in range(4, 9)]); L0, L1, L2 = 2*x[0]-x[2], 4-x[3], -4-x[4]; b = mul([x[1], x[0], R(1)], v0)
    res = biggest(comb((R(1), shift(b)), (R(-2), J(b)), (-L0, u), (-L1, shift(u)), (-L2, J(u)))); print('   k = %s; residual of s b - 2 J b = L0 u + L1 s u + L2 J u (exact by exact_opening.py): %s' % (K.str(25), small(res))); chk(L0); return u, b, L0, L1, L2
class System:
    """linear system A, c, z with rows (order, functional, row), in the unit of the opening"""
    def __init__(s, fn, K):
        O = json.load(open(fn)); q = lambda l: ev([R(Fr(x)) for x in l], K) if l else R(0); disc = q(O['disc'][0]); rt = disc.sqrt(); cv = lambda t: q(t[0])+rt*q(t[1])
        s.A = [[cv(t) for t in r][:i] for i, r in enumerate(O['A'])]; s.c = [cv(t) for t in O['c']]; s.z = [cv(t) for t in O['z']]; s.rows = [(o, [cv(t) for t in f], [cv(t) for t in r]) for o, f, r in O['rows']]; s.worst = R(0); s.log = []
        assert [o for o, f, r in s.rows[-6:]] == [7, 7, 8, 8, 8, 9]; e1, (R11, R12, R13, R14, R15, r9) = s.rows[0], s.rows[-6:]; assert e1[0] == 99; s.R7 = [e1, R11, R12, R13, R14, R15]; s.R8 = [e1, R13, R14, R15]; s.R9 = [e1, r9]; s.e1 = e1
    def row(s, use, target, j):
        """combination of independent rows with the given functional on P_j. It exists by proof; the weights come from a certified regular minor, so they are exact. The largest residual of all j+1 equations is recorded"""
        M = [[f[i] for o, f, r in use] for i in range(j+1)]; ids = pick(M, len(use)); w = solve1([M[i] for i in ids], [target[i] for i in ids]); s.worst = biggest([s.worst]+[dot(w, M[i])-target[i] for i in range(j+1)])
        return [dot([a for a, (o, f, r) in zip(w, use) if i < len(r)], [r[i] for o, f, r in use if i < len(r)]) for i in range(len(s.c))]
    def stage(s, o, x, f, use, prev=None, same=None):
        g = s.row(use, nJ(f[:o+1]), o-1); p = s.row(use, ns(f[:o+1], x), o-1) if prev is None else prev; n = len(s.c)
        if same is not None: s.log.append('entry of the multiplication row of stage %d at stage %d (0 by proof): %s; next entry %s' % (n+1, same+1, p[same].str(3), p[same+1].str(5)))
        m = [R(0) if i == same else q/(x-c) for i, (q, c) in enumerate(zip(p, s.c))]; s.A.append([g[i]+dot(m[i+1:], [r[i] for r in s.A[i+1:]]) for i in range(n)]); s.z.append(f[0]+dot(m, s.z)); s.c.append(x); s.rows.append((o, f, [-q for q in m]+[R(1)])); return s.rows[-1]
def pick(M, r):
    """r independent rows of M (len(M[0]) = r), from midpoints; a wrong choice makes the certified solve fail"""
    T = [[mid(x) for x in q] for q in M]; left = list(range(len(T))); out = []
    for j in range(r):
        i = left[0]
        for k in left:
            if abs(T[k][j]) > abs(T[i][j]): i = k
        left.remove(i); out.append(i); p = T[i][j]
        for k in left: q = T[k][j]/p; T[k] = [(a-q*b).mid() for a, b in zip(T[k], T[i])]
    return out
def words(S, rho, fn, I, e, top, H, n=200):
    """[N] random words: (H1), (H2) of Theorem E for the last row; coefficient rows. fn: functional of rho on monomials"""
    import random; g = random.Random(5); N = len(S.c); w1 = w2 = c1 = R(0)
    for _ in range(n):
        l = g.randint(0, e+1); v, co, d = [x.mid() for x in S.z], R(1), 0
        for _ in range(l):
            d += 1
            if g.random() < .5: v = [dot(S.A[i], v[:i]).mid() if i else R(0) for i in range(N)]; co = co/d
            else: v = [(a*b).mid() for a, b in zip(S.c, v)]
        for i in range(I+1):
            t = abs(dot([p*pows(c, i)[i] for p, c in zip(rho, S.c)], v)-co*fn[l+i])
            if l <= e or i < I: w1 = biggest([w1, t])
            else: c1 = biggest([c1, t])
        if l <= e: w2 = biggest([w2]+[dot(H[k], v)-(co if k == l else 0) for k in range(e+1)])
    print('   [N] %d random words: (H1), (H2) defect %s; coefficient rows %s; control (i = I, length e+1) %s' % (n, small(w1), small(w2), small(c1)), flush=True)
def join(S, rho, H, d, marks, ms, A1, B1, a, e, psi_scale):
    """the method of Theorem E (BUILD, Section 3), from its text. S in the unit s = q/d; marks: physical marks; ms: their stages (from 0); A1, B1: predictor and its dense rows on [0,1], scaled by a"""
    n1, n2, g, nd = len(A1), len(S.c), len(marks), len(B1); n = n1+n2; Z = [R(0)]*n; ext = lambda r: list(r)+[R(0)]*(n-len(r)); unit = lambda i: [R(int(i == j)) for j in range(n)]
    def lc(*s): s = [(q, r) for q, r in s if not q.is0()]; return [dot([q for q, _ in s], [r[j] for _, r in s]) for j in range(n)] if s else Z
    at = lambda Y, t: lc(*zip(pows(t, len(Y)-1), Y)); X2 = [1-d*c for c in S.c]; dp = pows(d, e+1)
    for t in rho: chk(t)
    for t in X2:
        for m in marks: chk(t-m)
    print('   (H3): all %d entries of rho nonzero, smallest %s; smallest distance node - mark %s; smallest distance of two marks %s' % (n2, small(least(rho)), small(least([t-m for t in X2 for m in marks])), small(least([marks[i]-marks[j] for i in range(g) for j in range(i)]))))
    A1 = [ext([a*t for t in r]) for r in A1]; Y = [Z]+[ext([t/(a**i*(i+1)) for t in B1[i]]) for i in range(nd)]; lag = []
    for i, m in enumerate(marks): q = prod(*[lin(t) for j, t in enumerate(marks) if j != i]); w = ev(q, m); lag.append([t/w for t in q])
    cor = [lc((R(1), A1[s]), (R(-1), at(Y, m))) for s, m in zip(ms, marks)]; Y = [lc((R(1), Y[k]), *[(lag[i][k], cor[i]) for i in range(g)]) if k < g else Y[k] for k in range(nd+1)]
    dY = [[t*k for t in Y[k]] for k in range(1, nd+1)]; Fv = [lc((R(1), unit(s)), (R(-1), at(dY, m))) for s, m in zip(ms, marks)]; Fp = [lc(*[(lag[i][k], Fv[i]) for i in range(g)]) for k in range(g)]; JF = [Z]+[[t/(k+1) for t in Fp[k]] for k in range(g)]
    # physical system: At = d A, coefficient rows H_i / d^i, rho with the functional psi of physical time
    mo = [lc(*[(R(Fr(factorial(i)*factorial(k), factorial(i+k+1))), JF[k]) for k in range(1, g+1)]) for i in range(e+1)]; AA = [list(r) for r in A1]; G = {}
    for s in range(n2-1, -1, -1):
        x = X2[s]; zs = rho[s]*psi_scale/prod(*[[x-m] for m in marks])[0]; w = lc(*[(H[i][s]/dp[i], mo[i]) for i in range(e+1)], *[(S.A[l][s]*d, G[l]) for l in range(s+1, n2)]); pos = len(AA); AA.append(lc((R(1), at(Y, x)), (1/zs, w))); G[s] = lc((zs, unit(pos)), (-zs, at(dY, x)), (-zs, at(Fp, x)))
    bb = lc((R(1), at(Y, R(1))), *[(R(Fr(1, k+1)), Fp[k]) for k in range(g)], *[(S.z[s], G[s]) for s in range(n2)]); assert all(AA[i][j].is0() for i in range(n) for j in range(i, n))
    print('   stages: %d + %d = %d, strictly lower triangular; largest radius %s' % (n1, n2, n, small(biggest([t.rad() for r in AA+[bb] for t in r])))); return [r[:i] for i, r in enumerate(AA)], bb
def compare(A, b, fn):
    n = len(b); st = {}; worst = R(0)
    for line in open(fn):
        t = line.split()
        if t and t[0] in ('a', 'b'): st[(int(t[1])-1, int(t[2])-1) if t[0] == 'a' else (n, int(t[1])-1)] = R(t[-1])
    for i, r in enumerate(A+[b]):
        for j, x in enumerate(r): y = st.get((i, j), R(0)); e = abs(x-y); e = e/abs(y) if abs(y) > R(1) else e; worst = biggest([worst, e])
    return worst
