"""N1 Lemma 1 (d_4 = 4), unit x = c_7 = c_8 = 1: r_7 = int_0^1 (on V_5), r_8 = f(1) (on V_6).
(a) Stage 9 of order 6: unknowns n_1..n_6 (N on t^j), al, be, ga, de; node c.
    N(J t^j) = al int_0^1 t^j + be,  N((t-c) t^j) = ga int_0^1 t^j + de,  j = 1..5.
(b) Stage 9 of order 5 (on V_5): N kills Jq and (t-u)q."""
import sympy as sp, itertools
from lib import t, J, qD
c = sp.symbols('c')
X = sp.symbols('n1:7') + sp.symbols('al be ga de')
n = X[:6]; al, be, ga, de = X[6:]
eqs = []
for j in range(1, 6):
    eqs.append(n[j]/(j + 1) - (al/sp.Integer(j + 1) + be))
    eqs.append(n[j] - c*n[j - 1] - (ga/sp.Integer(j + 1) + de))
M = sp.Matrix([[sp.diff(e, x) for x in X] for e in eqs])
print('(a) matrix', M.shape, 'generic rank:', M.rank(simplify=True))
print('   det M =', sp.factor(M.det()))
for v in M.nullspace(simplify=True):
    print('   generic null vector:', [sp.factor(x) for x in v])
for cv in [1, 0]:
    Mc = M.subs(c, cv)
    print(f'   c = {cv}: rank', Mc.rank(), ' null vectors:', [list(v) for v in Mc.nullspace()])
u = sp.symbols('u')
q = sp.expand(qD())
m = sp.symbols('m1:6')
Nf = lambda f, v: sum(v[i]*sp.Poly(sp.expand(f), t).coeff_monomial(t**(i + 1)) for i in range(5))
cand = {'int': [sp.Rational(1, i + 2) for i in range(5)], 'ev1': [1]*5,
        'd1+g d0': [(i + 1) + (1 - 1/u if i == 0 else 0) for i in range(5)]}
for nm, v in cand.items():
    ok = sp.simplify(Nf(J(q), v)) == 0 and sp.simplify(Nf(sp.expand((t - u)*q), v)) == 0
    print(f'(b) {nm} kills Jq and (t-u)q:', ok)
Mb = sp.Matrix([cand['int'], cand['ev1'], cand['d1+g d0']])
print('(b) gcd of 3x3 minors of the three functionals:', sp.factor(sp.gcd_list([sp.factor(Mb[:, list(cc)].det()) for cc in itertools.combinations(range(5), 3)])))
