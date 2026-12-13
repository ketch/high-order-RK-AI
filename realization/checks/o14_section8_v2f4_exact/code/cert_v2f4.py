"""Self-contained exact certificate for README Sec. 8, valuation two, endpoint end II-beta F4, a_{11,10} = 0.

Claim: at every solution of the direct system (v2lib.full_system without E13; k != 0) one has
   b in {6, 12}  or  Res_gamma(r2, r3)(b) = 0,
and Res_gamma(r2, r3) = const (b-12)^6 (b-11)^8 (b-10) (b-8)^8 (b-7)^4 (17b^3 - 199b^2 + 96b + 3312).
Everything below is exact arithmetic over Q (sympy); the pointwise arguments are in CHECK.md, Sec. 3.
Usage: python3 cert_v2f4.py      (about 10 s)
"""
import sympy as S
from v2lib import middle_matrix, Nmat, N7, E12_in_n, NS, X, Y, c, lam, b, k

gm = S.Symbol('gamma')
R = (1, 3, 4, 5)          # middle rows (1,1), (0,2), (1,2), (0,3)

# 1. identities on symbolic moments n1..n6
n = NS
eq = [None] + [S.expand(n[j] - X * n[j - 1] - lam * N7(j)) for j in range(1, 6)]
Rr = {i: S.expand(eq[i + 2] - (c + Y) * eq[i + 1] + c * Y * eq[i]) for i in (1, 2, 3)}
R4 = S.expand(6 * eq[5] - 15 * c * eq[4] + 10 * c**2 * eq[3])
assert all(not e.has(lam) for e in list(Rr.values()) + [R4])
D = 6 * n[4] - 15 * c * n[3] + 10 * c**2 * n[2]
A = 6 * n[5] - 15 * c * n[4] + 10 * c**2 * n[3]
Bp = 4 * n[5] - 9 * c * n[4] + 5 * c**2 * n[3]
assert S.expand(R4 - (A - X * D)) == 0
assert S.expand(E12_in_n(n) - (Bp - Y * D)) == 0
H = [None] + [S.expand(n[j] * D - n[j - 1] * A) for j in range(1, 6)]
rho = {i: S.expand(D * H[i + 2] - (c * D + Bp) * H[i + 1] + c * Bp * H[i]) for i in (1, 2, 3)}
for i in (1, 2, 3):
    # D^2 R_i - rho_i vanishes after X -> A/D, Y -> Bp/D (used where D != 0)
    assert S.simplify(S.together((D**2 * Rr[i]).subs({X: A / D, Y: Bp / D}) - rho[i])) == 0
print('[X] R_1..R_4 are combinations of the five stage-nine equations (lam cancels); R_4 = A - X D, '
      '120 N(J^2 q) = Bp - Y D; D^2 R_i = rho_i after X = A/D, Y = Bp/D')

# 2. the cofactor chart
M = middle_matrix()
MR = M.extract(list(R), list(range(5)))
v = [S.expand((-1)**j * MR.extract(list(range(4)), [i for i in range(5) if i != j]).det(method='berkowitz'))
     for j in range(5)]
gam = S.gcd_list(v)
u = [S.cancel(x / gam) for x in v]
den = S.ilcm(*[S.Poly(x, b, k).clear_denoms()[0] for x in u])
u = [S.expand(x * den) for x in u]
assert all(S.expand(sum(MR[r, j] * u[j] for j in range(5))) == 0 for r in range(4))
print('[X] chart rows', R, ': content of the cofactor vector', S.factor(gam), '; M_R u = 0 identically;'
      ' u has total degree', max(S.Poly(x, b, k).total_degree() for x in u))
Nm = Nmat()
nn = [S.expand(sum(Nm[j, i] * u[i] for i in range(5))) for j in range(6)]
sub = dict(zip(n, nn))

# 3. rho2, rho3 on the chart
r = {}
for i, kpow in ((2, 4), (3, 4)):
    p = S.Poly(S.expand(rho[i].subs(sub)), b, k, c)
    q, rem = S.div(p, S.Poly(k**kpow * (b - 12) * (b - 6), b, k, c))
    assert rem.is_zero
    degs = {m[1] + m[2] for m in q.monoms()}
    assert len(degs) == 1
    d = degs.pop()
    rr = S.Poly(S.expand(q.as_expr().subs(c, gm * k) / k**d), b, gm)
    assert not rr.as_expr().has(k)
    r[i] = rr
    print('[X] rho_%d(n(u), c) = k^%d (b-12)(b-6) * (binary form of degree %d in (c,k) over Z[b]); r_%d(b,gamma): '
          'degree %d in gamma' % (i, kpow, d, i, rr.degree(gm)))
R23 = S.Poly(S.resultant(r[2].as_expr(), r[3].as_expr(), gm), b)
print('[X] Res_gamma(r_2, r_3) =', S.factor(R23.as_expr()))
fl = S.factor_list(R23.as_expr())
roots = sorted(str(f) for f, e in fl[1])
print('[X] irreducible factors:', roots)
assert set(roots) == {'b - 12', 'b - 11', 'b - 10', 'b - 8', 'b - 7', '17*b**3 - 199*b**2 + 96*b + 3312'}
print('CONCLUSION [P, X]: every solution with k != 0 has b in {6, 7, 8, 10, 11, 12} or 17b^3 - 199b^2 + 96b + 3312 = 0')
