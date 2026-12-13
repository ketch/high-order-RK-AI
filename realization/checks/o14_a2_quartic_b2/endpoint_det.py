"""Endpoint fibres w = w0 in {0, 1}, eliminating q (own construction).
At w = w0 the eight central forms and the left quartic tail are bilinear in q in P^3 (f = (t-G) q,
q = q1 t + ... + q4 t^4) and g in P^4, with coefficients of degree <= 1 in G.  A common zero gives
a nonzero kernel vector (the quartic Veronese vector of g) of the 126 x 70 matrix M(G) of the 4x4
minors in q (rows: four of the nine forms; columns: quartic monomials in g).  For two random integer
70 x 126 row combinations S_i, R_i(G) = det(S_i M(G)) vanishes at every admissible G.  We compute R_i
exactly (degree <= 280, integer evaluation and interpolation; M(G) through evaluation at 70 integer
points and the constant Vandermonde matrix) and their exact gcd over Q.
Usage: endpoint_det.py w0 seed out"""
import sys, random, itertools, json
from fractions import Fraction
import sympy as sp
from flint import fmpz_mat, fmpq_poly, fmpq, fmpz_poly
from forms import *
w0 = int(sys.argv[1]); seed = int(sys.argv[2]); out = sys.argv[3]
side = sys.argv[4] if len(sys.argv) > 4 else 'L'
qq, rr, f, g = shapes()
gvs = sp.symbols('g1:6')
gg = {j + 1: gvs[j] for j in range(5)}
if side == 'L':      # left tail: unknowns q (P^3), g (P^4), scalar G
    F = central_forms(f, gg) + [B(J(J(qq)), pmul(lin(1 - w), gg))]
else:                # right tail: unknowns r (P^3), f (P^4), scalar H; renamed r->q, f->g, H->G
    ff = gg
    F = central_forms(ff, g) + [B(pmul(lin(w), ff), J(J(rr)))]
    F = [x.subs({**{r[i]: q[i] for i in range(4)}, H: G}, simultaneous=True) for x in F]
F = [sp.expand(x.subs(w, w0)) for x in F]
# coefficient tensors: C[k][e][i][j] coefficient of G^e q_i g_j
C = []
for x in F:
    P = sp.Poly(x, G, *q, *gvs)
    T = [[[0] * 5 for _ in range(4)] for _ in range(2)]
    den = 1
    for mon, c in P.terms():
        den = sp.ilcm(den, sp.fraction(c)[1])
    for mon, c in P.terms():
        e = mon[0]; i = [k for k in range(4) if mon[1 + k]][0]; j = [k for k in range(5) if mon[5 + k]][0]
        T[e][i][j] = int(c * den)
    C.append(T)
rnd = random.Random(seed)
mons = [m for m in itertools.product(range(5), repeat=5) if sum(m) == 4]
assert len(mons) == 70
while True:
    pts = [[rnd.randint(-5, 5) for _ in range(5)] for _ in range(70)]
    V = fmpz_mat([[int(sp.prod([a**e for a, e in zip(p, m)])) for m in mons] for p in pts])
    if V.det() != 0: break
subsets = list(itertools.combinations(range(9), 4))
S = [fmpz_mat([[rnd.randint(-3, 3) for _ in range(126)] for _ in range(70)]) for _ in range(2)]
def Evals(Gv):
    # rows: points; columns: subsets; entry: 4x4 minor (in q) at g = point
    E = []
    for p in pts:
        L = [[sum((C[k][0][i][j] + C[k][1][i][j] * Gv) * p[j] for j in range(5)) for i in range(4)] for k in range(9)]
        E.append([fmpz_mat([L[k] for k in sub]).det() for sub in subsets])
    return fmpz_mat(E)          # 70 x 126 = V * M(G)^T
N = 281
xs = list(range(-140, -140 + N + 4))
vals = [[], []]
for x in xs:
    Et = Evals(x).transpose()   # 126 x 70 = M(G) V^T
    for i in range(2):
        vals[i].append(int((S[i] * Et).det()))
res = []
for i in range(2):
    c = [Fraction(y) for y in vals[i][:N]]
    for jj in range(1, N):
        for k in range(N - 1, jj - 1, -1):
            c[k] = (c[k] - c[k - 1]) / (xs[k] - xs[k - jj])
    Fq = lambda z: fmpq(z.numerator, z.denominator)
    P = fmpq_poly([Fq(c[N - 1])])
    for k in range(N - 2, -1, -1):
        P = P * fmpq_poly([-xs[k], 1]) + fmpq_poly([Fq(c[k])])
    assert all(P(x) == y for x, y in zip(xs, vals[i])), 'interpolation check failed'
    res.append(P.numer())
    print(f'R_{i} degree', P.degree(), flush=True)
d = res[0].gcd(res[1])
cc, fac = d.factor()
txt = ' * '.join(f'({fct})^{m}' for fct, m in fac)
print(f'[X] w0 = {w0}: gcd over Q of the two projected determinants in G: degree {d.degree()}:', txt)
json.dump({'w0': w0, 'factors': [[[int(a) for a in fct.coeffs()], m] for fct, m in fac]}, open(out, 'w'))
