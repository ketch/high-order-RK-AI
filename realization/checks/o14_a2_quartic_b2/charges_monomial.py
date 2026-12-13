"""Local order of Q_L on the moving branch of the central curve through a constant-section point
(t^j, g_j) at a node w0 where the branch meets the section (j = 5, w0 = 1/2 is the case used in (c)).
Exact arithmetic over Q with bivariate truncated power series in (x, e), e = w - w0.
Method: choose one shape coordinate x and seven of the eight central equations whose 7x7 Jacobian in
the other seven coordinates is invertible at the point; solve them for u(x, e) (implicit function);
the eighth equation becomes R(x, e) = x^j S(x, e) (the factor x^j is the section with multiplicity j,
checked below to the truncation order; it also follows from the generic local multiplicity j);
S(0, e) has a simple zero at e = 0, so the moving branch is {S = 0}, smooth with uniformizer x.
Then Q_L along the branch is expanded in x and its order is reported.
Usage: charges_monomial.py j w0 D   (D = total-degree truncation)"""
import sys
from fractions import Fraction
import sympy as sp
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from forms import w
from cuts import central_matrices, constant_sections, fv, gv

j = int(sys.argv[1]); w0 = sp.Rational(sys.argv[2]); D = int(sys.argv[3])
Ms = central_matrices()
cs = [c for c in constant_sections() if c[0] == 'L' and c[1] == j][0]
fc = [sp.nsimplify(c) for c in cs[2]]; gc = [sp.nsimplify(c) for c in cs[3]]; gc = [c / gc[0] for c in gc]
R_, X, Ee = ring('x,e', QQ)

def trunc(p, d=D):
    return R_({m: c for m, c in p.items() if m[0] + m[1] < d})

def mul(a, b):
    return trunc(a * b)

# unknown slots: f_i (i != j-1) and g_i (i != 0); value = base + perturbation
fslots = [i for i in range(5) if i != j - 1]; gslots = [i for i in range(1, 5)]
nun = 8
wv = QQ(w0.p, w0.q) + Ee
# coefficient matrices as polynomials in e
Mk = []
for M in Ms:
    Mk.append([[R_(0) + sum((QQ(sp.Poly(M[a, b], w).coeff_monomial(w**t).p, sp.Poly(M[a, b], w).coeff_monomial(w**t).q) * wv**t
                              for t in range(3)), R_(0)) for b in range(5)] for a in range(5)])
Mk = [[[trunc(x) for x in row] for row in M] for M in Mk]

def shapes(vals):
    F = [R_(QQ(fc[i].p, fc[i].q)) for i in range(5)]
    G = [R_(QQ(gc[i].p, gc[i].q)) for i in range(5)]
    for s, i in enumerate(fslots): F[i] = F[i] + vals[s]
    for s, i in enumerate(gslots): G[i] = G[i] + vals[4 + s]
    return F, G

def equations(vals):
    F, G = shapes(vals)
    out = []
    for M in Mk:
        tot = R_(0)
        for a in range(5):
            if F[a] == 0: continue
            row = R_(0)
            for b in range(5):
                if M[a][b] != 0 and G[b] != 0:
                    row += mul(M[a][b], G[b])
            tot += mul(F[a], trunc(row))
        out.append(trunc(tot))
    return out

# Jacobian at the point (x = e = 0): linear coefficients
zero = [R_(0)] * nun
J = sp.zeros(8, nun)
for s in range(nun):
    vals = [R_(0)] * nun; vals[s] = X
    E = equations(vals)
    for k in range(8):
        J[k, s] = sp.Rational(str(E[k].coeff(X))) if E[k] != 0 else 0
print(f'j = {j}, w0 = {w0}: rank of the 8x8 shape Jacobian at the point:', J.rank())
choice = None
for c in range(nun):
    for drop in range(8):
        rows = [k for k in range(8) if k != drop]; cols = [s for s in range(nun) if s != c]
        if J.extract(rows, cols).det() != 0:
            choice = (c, drop); break
    if choice: break
c, drop = choice
rows = [k for k in range(8) if k != drop]; cols = [s for s in range(nun) if s != c]
J7inv = J.extract(rows, cols).inv()
print('uniformizer slot', c, '; residual equation', drop + 1)
# fixed point iteration u <- u - J7^{-1} E_rows(u)
u = [R_(0)] * 7
for it in range(D + 1):
    vals = [None] * nun; vals[c] = X
    for t, s in enumerate(cols): vals[s] = u[t]
    E = equations(vals)
    Er = [E[k] for k in rows]
    u = [trunc(u[t] - sum((QQ(J7inv[t, r].p, J7inv[t, r].q) * Er[r] for r in range(7)), R_(0))) for t in range(7)]
vals = [None] * nun; vals[c] = X
for t, s in enumerate(cols): vals[s] = u[t]
E = equations(vals)
print('seven equations solved to the truncation:', all(E[k] == 0 for k in rows))
Rres = E[drop]
low = [m for m in Rres.keys() if m[0] < j]
print(f'[X] terms x^k e^m with k < {j} in the residual equation (to total degree {D}):', len(low))
S = R_({(m[0] - j, m[1]): cf for m, cf in Rres.items() if m[0] >= j})
Ds = D - j
A0 = S.coeff(R_(1)) if S != 0 else 0
A1 = S.coeff(Ee)
print('[X] S(0,0) = 0:', A0 == 0, '; dS/de(0,0) =', A1, '(nonzero: smooth branch, transverse)')
# solve S(x, e(x)) = 0, e(x) = O(x), univariate series in x truncated at degree Ds
def compose(p, ex, d):
    """substitute e = ex(x) (series in x) into bivariate p, truncate x-degree < d"""
    out = R_(0); powe = [R_(1)]
    maxm = max((m[1] for m in p.keys()), default=0)
    for t in range(maxm): powe.append(R_({mm: cc for mm, cc in (powe[-1] * ex).items() if mm[0] < d}))
    for m, cf in p.items():
        if m[0] < d:
            out += R_({mm: cc for mm, cc in (X**m[0] * powe[m[1]] * cf).items() if mm[0] < d})
    return out
ex = R_(0)
for it in range(Ds + 1):
    val = compose(S, ex, Ds)
    ex = R_({mm: cc for mm, cc in (ex - val * (1 / A1)).items() if mm[0] < Ds})
print('branch: e(x) =', ' + '.join(f'{ex.coeff(X**k)} x^{k}' for k in range(1, 4)), '+ ...; residual vanishes:', compose(S, ex, Ds) == 0)
# shapes along the branch, truncated at x-degree Dq
Dq = Ds
F, G = shapes([X if s == c else u[cols.index(s)] for s in range(nun)])
F = [compose(p, ex, Dq) for p in F]; G = [compose(p, ex, Dq) for p in G]
wx = QQ(w0.p, w0.q) + ex
# Q_L by the 4x4 determinant formula of round three
from forms import B as Bpair, J as Jint, pmul, lin
def moment_coeffs():
    # m_i = sum_j (c0 + c1 w) g_j
    gsym = {jj + 1: gv[jj] for jj in range(5)}
    out = []
    for i in range(5):
        mi = sp.expand(Bpair(Jint(Jint({i + 1: sp.Integer(1)})), pmul(lin(1 - w), gsym)))
        out.append([(sp.Poly(mi, gv[jj], w).coeff_monomial(gv[jj]), sp.Poly(mi, gv[jj], w).coeff_monomial(gv[jj] * w)) for jj in range(5)])
    return out
mc = moment_coeffs()
tr = lambda p: R_({mm: cc for mm, cc in p.items() if mm[0] < Dq})
q = lambda r: QQ(r.p, r.q)
m = [tr(sum(((q(mc[i][jj][0]) + q(mc[i][jj][1]) * wx) * G[jj] for jj in range(5)), R_(0))) for i in range(5)]
a = F; a4 = a[4]
b = tr(-sum((a[i] * m[i + 1] for i in range(4)), R_(0)))
dd = tr(-a4 * sum((a[i] * m[i + 2] for i in range(3)), R_(0)) - a[3] * b)
Mx = [[m[0], m[1], m[2], tr(a4 * m[3])], [m[1], m[2], m[3], tr(a4 * m[4])], [m[2], m[3], m[4], b], [tr(a4 * m[3]), tr(a4 * m[4]), b, dd]]
from itertools import permutations
det = R_(0)
for perm in permutations(range(4)):
    sgn = 1
    for i in range(4):
        for k in range(i + 1, 4):
            if perm[i] > perm[k]: sgn = -sgn
    tt = R_(1)
    for i in range(4): tt = tr(tt * Mx[i][perm[i]])
    det += sgn * tt
det = tr(det)
ords = sorted(mm[0] for mm in det.keys())
print(f'[X] order of Q_L along the moving branch at (t^{j}, g_{j}), w0 = {w0}:',
      (ords[0] if ords else f'>= {Dq}'), f'(series known to x^{Dq - 1})')
