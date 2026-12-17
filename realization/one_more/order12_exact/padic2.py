"""p-adic lifting in the Galois ring GR(p^k, 2) = (Z/p^k)[T]/(T^2 + g1 T + g0) of the genuine middle solutions (generic
branch) whose coordinates lie in F_p or F_(p^2), and a test whether the F_p-rational v6 values (lifted to Z_p) form
small Galois orbits: rational reconstruction of the elementary symmetric functions of each subset.
python3 padic2.py PRIME OUT_FILE NSTEPS"""
import sys, itertools, math
from fractions import Fraction as Fr
import flint
from padic import system, intpoly, dterms, ratrec
import msparse, exact_halves as H, fields
from point1 import left_x, full_point
p, OUT, NSTEPS = int(sys.argv[1]), sys.argv[2], int(sys.argv[3])
S = system(); ST = [intpoly(e) for e in S]; DT = [[dterms(t, i) for i in range(5)] for t in ST]
P = msparse.parse(OUT); assert P['p'] == p
e = flint.nmod_poly(P['elim'], p); den = flint.nmod_poly(P['den'], p)
class GR:
    m = None; g0 = None; g1 = None          # modulus p^k, T^2 = -g1 T - g0
    __slots__ = ('a', 'b')
    def __init__(s, a, b=0): s.a, s.b = a % GR.m, b % GR.m
    def __add__(s, o): o = o if isinstance(o, GR) else GR(o); return GR(s.a+o.a, s.b+o.b)
    __radd__ = __add__
    def __sub__(s, o): o = o if isinstance(o, GR) else GR(o); return GR(s.a-o.a, s.b-o.b)
    def __neg__(s): return GR(-s.a, -s.b)
    def __mul__(s, o):
        o = o if isinstance(o, GR) else GR(o)
        c0 = s.a*o.a; c1 = s.a*o.b+s.b*o.a; c2 = s.b*o.b
        return GR(c0-c2*GR.g0, c1-c2*GR.g1)
    __rmul__ = __mul__
    def unit(s): return (s.a % p, s.b % p) != (0, 0) and s.norm() % p != 0
    def norm(s): return (s.a*s.a-GR.g1*s.a*s.b+GR.g0*s.b*s.b) % GR.m      # N(a + bT) = a^2 - g1 a b + g0 b^2
    def inv(s):
        n = s.norm(); ni = pow(n, -1, GR.m)
        return GR((s.a-GR.g1*s.b)*ni, -s.b*ni)                            # conj(a + bT) = a + b T' = (a - g1 b) - b T
    def __eq__(s, o): o = o if isinstance(o, GR) else GR(o); return s.a == o.a and s.b == o.b
def ev(terms, x):
    r = GR(0)
    for mon, c in terms:
        t = GR(c)
        for xi, k in zip(x, mon):
            for _ in range(k): t = t*xi
        r = r+t
    return r
def ev_fast(terms, x):
    pw = [[GR(1)] for _ in x]
    r = GR(0)
    for mon, c in terms:
        t = GR(c)
        for i, k in enumerate(mon):
            while len(pw[i]) <= k: pw[i].append(pw[i][-1]*x[i])
            if k: t = t*pw[i][k]
        r = r+t
    return r
def solve(J, f):
    n = len(f); A = [row[:]+[f[i]] for i, row in enumerate(J)]
    for c in range(n):
        k = next(i for i in range(c, n) if A[i][c].unit()); A[c], A[k] = A[k], A[c]
        iv = A[c][c].inv(); A[c] = [v*iv for v in A[c]]
        for i in range(n):
            if i != c and not A[i][c] == 0:
                fct = A[i][c]; A[i] = [u-fct*v for u, v in zip(A[i], A[c])]
    return [A[i][n] for i in range(n)]
H.set_field(fields.fq_conv)
lifted = []; lifted_mod = {}
for g, mult in e.factor()[1]:
    if g.degree() > 2: continue
    fields.FQ.m = g; T = fields.FQ(flint.nmod_poly([0, 1], p)); dv = fields.FQ(den); vals = {}
    for k, v in enumerate(P['vars'][:-1]): vals[v] = -fields.FQ(flint.nmod_poly(P['params'][k], p))/dv
    r = T
    for c, v in zip(P['lin'][:-1], P['vars'][:-1]): r = r-vals[v]*c
    vals[P['vars'][-1]] = r/P['lin'][-1]
    try:
        A_, x6, x8, x9, x10 = left_x(vals['v6'], vals['v8'], vals['a'], vals['v10'])
        F = H.left_functionals(A_, x6, x8, x9, x10, H.Q(0)); JF = H.J(F['f5'])
        lam = [H.pair([H.Q(0)]*k+[H.Q(1)], JF) for k in range(6)]; d = 2*lam[3]/(3*lam[2])
        X = full_point(vals['v6'], vals['v8'], vals['a'], vals['v10'], d, H.Q(Fr(2, 5)))
        R = H.right_half(H.Q(Fr(7, 5)), H.Q(Fr(2, 3)), H.Q(Fr(4, 5)), X)
    except ZeroDivisionError: continue
    gc = [int(c) for c in g.coeffs()] if g.degree() == 2 else [0, 0, 1]   # for degree 1 use T^2 (unused)
    if g.degree() == 2:
        lc = gc[2]; GR.g0 = gc[0]*pow(lc, -1, p); GR.g1 = gc[1]*pow(lc, -1, p)
    else:
        GR.g0, GR.g1 = 1, 0     # dummy ring; values have b = 0 ... use T^2 = -1 (irrelevant: elements stay in the a-part)
    GR.m = p
    def toGR(x):
        co = [int(c) for c in x.v.coeffs()]+[0, 0]
        if g.degree() == 1: return GR(co[0])
        return GR(co[0], co[1])
    x = [toGR(vals[k]) for k in ('v6', 'v8', 'a', 'v10')]+[toGR(d)]
    assert all(ev_fast(t, x) == 0 for t in ST)
    m = p
    for _ in range(NSTEPS):
        m = m*m; GR.m = m
        x = [GR(xi.a, xi.b) for xi in x]
        if g.degree() == 2: GR.g0 %= m; GR.g1 %= m
        f = [ev_fast(t, x) for t in ST]; J = [[ev_fast(dt, x) for dt in row] for row in DT]
        dx = solve(J, f); x = [xi-di for xi, di in zip(x, dx)]
    assert all(ev_fast(t, x) == 0 for t in ST)
    lifted.append((g.degree(), x)); lifted_mod[id(x)] = (GR.g0, GR.g1)
print('lifted', len(lifted), 'genuine points with coordinates in F_p or F_p^2 to p^%d' % (2**NSTEPS), flush=True)
# factors over Z_p of the v6-polynomial known here: linear (v6 in Z_p) and quadratic (conjugate pairs in GR)
facs = []
for dg, x in lifted:
    v = x[0]
    if v.b == 0: f = [(-v.a) % GR.m, 1]
    else:
        g0, g1 = lifted_mod[id(x)]
        tr = (2*v.a-g1*v.b) % GR.m; nr = (v.a*v.a-g1*v.a*v.b+g0*v.b*v.b) % GR.m
        f = [nr, (-tr) % GR.m, 1]
    if f not in facs: facs.append(f)
print('distinct factors of the v6-polynomial over Z_p available:', [len(f)-1 for f in facs])
M = GR.m
def pmul(f, g):
    r = [0]*(len(f)+len(g)-1)
    for i, a in enumerate(f):
        for j, b in enumerate(g): r[i+j] = (r[i+j]+a*b) % M
    return r
for rsz in range(1, len(facs)+1):
    for sub in itertools.combinations(range(len(facs)), rsz):
        f = [1]
        for i in sub: f = pmul(f, facs[i])
        rec = [ratrec(c, M) for c in f[:-1]]
        ok = all(z is not None and len(str(z)) < len(str(M))//3 for z in rec)
        print('product of factors %s (degree %d): coefficients %s' % ([len(facs[i])-1 for i in sub], len(f)-1, 'reconstruct to small rationals: %s' % [str(z) for z in rec] if ok else 'do not reconstruct'), flush=True)
