"""Second exact check of Lemma lem:v2f4 (sec4_aa_ranks.tex), own route.

Setting (note): m = 2, endpoint end (left) in state II-beta with flag F4 and a_{11,10} = 0,
central nodes 0 and lambda (lambda != 0, 1).  Then N_9(t^k) = <J^2 g, t^k> (k = 1..6) up to
a nonzero factor, g a nonzero partner in the kernel of the six middle rows, and
   (S1_j)  N_9((t - X) t^j) = rho N_7(t^j),  N_7(p) = p(zeta) - Upsilon(zeta/xi) p(xi),  j = 1..5
   (S2)    N_9(J^2 q) = 0,  q = t (t - xi)(t - xi/2)(t - zeta),
with xi != 0, zeta not in {0, xi}.
Claim: beta in {6,7,8,10,11,12} or 17 b^3 - 199 b^2 + 96 b + 3312 = 0.

Route of this check (different from the note's):
 1. the four rows (1,1),(0,2),(1,2),(0,3) have rank 4 whenever lambda != 0 and beta not in {10,11}
    (Groebner basis of the reduced cofactors contains lambda^4), so g is proportional to the reduced
    cofactor vector gamma;
 2. the moments nu_k = <J^2 gamma, t^k> for k = 2..6 are lambda^(k-2) w_k(beta) (exact);
 3. use only S1_j for j = 2..5 and S2, in units of lambda (lambda = 1 after scaling nodes);
    these are linear in (1, X, rho'): all 3x3 minors of the 4x3 matrix vanish;
 4. eliminate zeta and xi by resultants against S2, removing only factors that are nonzero at
    admissible points (xi, zeta, zeta - xi), and take the gcd over pairs.
"""
import sys, time
import sympy as sp
from math import factorial as F
from common import fphys, moment_matrix, ROWS6, b, lam, t, Upsilon
import flint

T0 = time.time()
out = []
def log(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)

m = 2
f = fphys(m)
M = moment_matrix(f, ROWS6)
# step 1: cofactors of rows (1,1),(0,2),(1,2),(0,3)
idx = [ROWS6.index(r) for r in [(1, 1), (0, 2), (1, 2), (0, 3)]]
S = M.extract(idx, list(range(5)))
cof = [sp.expand((-1) ** k * S.extract(list(range(4)), [c for c in range(5) if c != k]).det()) for k in range(5)]
G = sp.gcd_list(cof)
log('content of cofactors:', sp.factor(G))
gam = [sp.cancel(c / G) for c in cof]
den = sp.ilcm(*[sp.fraction(sp.together(x))[1] for x in gam])
gam = [sp.expand(x * den) for x in gam]
cg = sp.igcd(*[int(c) for x in gam for c in sp.Poly(x, b, lam).coeffs()])
gam = [sp.expand(x / cg) for x in gam]
log('reduced cofactors (total degrees):', [sp.Poly(x, b, lam).total_degree() for x in gam])
GB = sp.groebner(gam, lam, b, order='lex')
log('lex GB of reduced cofactors:', GB.exprs)
assert any(sp.expand(e - lam ** 4) == 0 for e in GB.exprs), 'lambda^4 not in the ideal'
log('=> common zeros of the reduced cofactors have lambda = 0 [X]')
# all six rows applied to gamma
res = [sp.factor(sp.expand(sum(M[r, c] * gam[c] for c in range(5)))) for r in range(6)]
for r, x in zip(ROWS6, res):
    log('row', r, 'applied to gamma:', 'zero' if x == 0 else 'nonzero (%d chars)' % len(str(x)))

# step 2: moments
nu = [sp.factor(sum(gam[j - 1] * sp.Rational(F(j) * F(k), F(j + k + 3)) for j in range(1, 6))) for k in range(1, 7)]
c6 = nu[5] / lam ** 4
w = {k: sp.factor(nu[k - 1] / (c6 * lam ** (k - 2))) for k in range(2, 7)}
for k in range(2, 7):
    log('nu_%d = c * lambda^%d * (%s)' % (k, k - 2, w[k]))
    assert sp.diff(w[k], lam) == 0
expect = {2: (b - 12) * (b - 11) * (b - 10) * (b - 9) / 360, 3: -(b - 12) * (b - 11) * (b - 10) / 120,
          4: (b - 12) * (b - 11) / 30, 5: -(b - 12) / 6, 6: sp.Integer(1)}
assert all(sp.expand(w[k] - expect[k]) == 0 for k in range(2, 7))
log('w_k as expected [X]')

# step 3: units of lambda: nu_k = lambda^(k-2) w_k, nodes xi = lambda*xh etc.  Equations S1_j (j>=2):
#   lambda^(j-1) w_{j+1} - lambda X lambda^(j-2) w_j = rho lambda^j u_j(xh, zh)
# divide by lambda^(j-1):  w_{j+1} - Xh w_j = (rho*lambda) u_j(xh,zh).  S2 is homogeneous of degree 4
# in (xi, zeta, lambda) with nu_k of weight k-2 -> divide by lambda^4.
xi, ze, X, rho = sp.symbols('xi zeta X rho')
def u(j):
    return sp.together(ze ** j - Upsilon(ze / xi) * xi ** j)
# 4x3 matrix rows j=2..5: (w_{j+1}, -w_j, -U_j) with U_j = u_j * xi^3 / (zeta^2 (zeta - xi)) (nonzero factor)
U = {}
for j in range(2, 6):
    q = sp.factor(u(j) * xi ** 3 / (ze ** 2 * (ze - xi)))
    q = sp.expand(sp.cancel(q))
    assert sp.fraction(sp.together(q))[1] == 1
    U[j] = q
    log('U_%d =' % j, sp.factor(q))
A = sp.Matrix([[w[j + 1], -w[j], -U[j]] for j in range(2, 6)])
minors = []
from itertools import combinations
for rows in combinations(range(4), 3):
    d = sp.factor(A.extract(list(rows), [0, 1, 2]).det())
    minors.append(d)
    log('minor rows', [r + 2 for r in rows], ':', d)
# S2 in units of lambda:  4 w6 - (6 zeta + 9 xi) w5 + (15 xi zeta + 5 xi^2) w4 - 10 xi^2 zeta w3
q = sp.expand(t * (t - xi) * (t - xi / 2) * (t - ze))
J2q = sp.Poly(sp.integrate(sp.integrate(q, (t, 0, t)), (t, 0, t)), t)
S2 = sp.expand(120 * sum(cf * w[mon[0]] for mon, cf in J2q.terms()))
log('S2 =', sp.factor(S2))
S2_note = 4 * w[6] - (6 * ze + 9 * xi) * w[5] + (15 * xi * ze + 5 * xi ** 2) * w[4] - 10 * xi ** 2 * ze * w[3]
assert sp.expand(S2 - S2_note) == 0

# step 4: eliminate with flint
ctx = flint.fmpz_mpoly_ctx.get(('b', 'x', 'z'), 'lex')
def to_fl(e):
    e = sp.expand(e)
    num, dd = sp.fraction(sp.together(e))
    P = sp.Poly(sp.expand(num), b, xi, ze)
    d = {tuple(mon): int(c) for mon, c in P.terms()}
    return ctx.from_dict(d)
S2f = to_fl(S2)
Mf = [to_fl(sp.numer(sp.together(mm))) for mm in minors]
bad = [ctx.gens()[1], ctx.gens()[2], ctx.gens()[2] - ctx.gens()[1]]
def strip(P):
    """remove factors xi, zeta, zeta - xi (nonzero at admissible points); keep track"""
    fac = P.factor()
    keep = ctx.from_dict({(0, 0, 0): 1})
    for g_, e in fac[1]:
        if any(g_ == x or g_ == -x for x in bad):
            continue
        keep = keep * g_ ** e
    return keep
Rz = []
for i, P in enumerate(Mf):
    P = strip(P)
    if P.is_constant():
        log('minor', i, 'is a nonzero constant times removed factors -> no solution')
    R = S2f.resultant(P, 'z')
    R = strip(R)
    Rz.append(R)
    log('Res_zeta(S2, minor %d): degrees' % i, R.degrees())
Rb = []
for i, j in combinations(range(len(Rz)), 2):
    R = Rz[i].resultant(Rz[j], 'x')
    if R.is_zero():
        log('pair', i, j, ': resultant identically zero (common factor)')
        continue
    fac = R.factor()
    fs = [(str(g_), e) for g_, e in fac[1]]
    log('pair', i, j, ': Res_xi factors:', fs)
    Rb.append(R)
# gcd over all nonzero pair eliminants
g_ = Rb[0]
for R in Rb[1:]:
    g_ = g_.gcd(R)
log('gcd over pairs:', [(str(a), e) for a, e in g_.factor()[1]])
log('time %.1f s' % (time.time() - T0))
