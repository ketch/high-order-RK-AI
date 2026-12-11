"""Exact check of the classical-profile curve found numerically (curve.py, curve_theta.py):
beta([.]) = th, beta = 0 on order 3, beta on order 4 = (-th/120 + th^2/2, -th/60 - th^2, -th/40 - th^2/2, -th/20 - 3 th^2) at the words
(AAA, ACA, CAA, CCA) (fitted from curve_theta.py at th = 1/20, 1/10, 1/30, -1/20),
beta = 0 on order 5.  (1) For p = 5, 6 all Schur complements vanish identically in th (sympy, exact), so gamma_beta
has the classical profile for every th; gamma != e.  (2) p = 7: keep orders <= 5 and solve for beta on order 6
(16 unknowns; the order-7 equations are linear in them): consistent or not, over Q(th)."""
import sympy as sp
import cat
from curve import coords_of, schur_eqs

th = sp.Symbol("th")


def inv_sp(S):
    M = sp.Matrix(S).inv()
    return [[M[i, j] for j in range(M.cols)] for i in range(M.rows)]


base = {cat.word_tree("A"): th}
R = sp.Rational
for w, v in zip(("AAA", "ACA", "CAA", "CCA"), (-th * R(1, 120) + th ** 2 / 2, -th * R(1, 60) - th ** 2,
                                              -th * R(1, 40) - th ** 2 / 2, -th * R(1, 20) - 3 * th ** 2)):
    base[cat.word_tree(w)] = v


def gamma_sym(p, extra):
    trees = cat.caterpillars(p)
    beta = {t: sp.Integer(0) for t in trees}
    beta.update({t: v for t, v in base.items() if t in beta})
    beta.update(extra)
    one = sp.Integer(1)
    g = cat.conjugate(beta, trees, one)
    return {t: sp.expand(v) for t, v in g.items()}


for p in (5, 6):
    g = gamma_sym(p, {})
    eqs = [sp.simplify(sp.expand(e)) for e in schur_eqs(g, p, inv_sp)]
    nz = [e for e in eqs if e != 0]
    e = cat.exact_flow(cat.caterpillars(p), sp.Integer(1))
    dif = {cat.order(t): sp.factor(g[t] - e[t]) for t in g if cat.order(t) == 3}
    print("p=%d: %d Schur equations, nonzero after expansion: %d; gamma - e on order 3 (one tree): %s"
          % (p, len(eqs), len(nz), list(dif.values())[0]))

p = 7
z = sp.symbols("z0:16")
o6 = [cat.word_tree(w) for w in cat.cat_words(5)]
g = gamma_sym(p, dict(zip(o6, z)))
eqs = [sp.expand(sp.together(e)) for e in schur_eqs(g, p, inv_sp)]
eqs = [sp.numer(sp.together(e)) for e in eqs]
eqs = [sp.expand(e) for e in eqs if sp.expand(e) != 0]
degs = set(sp.Poly(e, *z).total_degree() for e in eqs)
print("p=7: %d nonzero Schur equations; total degrees in the order-6 unknowns: %s" % (len(eqs), degs))
lin = [e for e in eqs if sp.Poly(e, *z).total_degree() <= 1]
print("p=7: %d equations of degree <= 1 in z" % len(lin))
const = [sp.factor(e) for e in eqs if sp.Poly(e, *z).total_degree() == 0]
print("p=7: equations free of z (must vanish for a solution):", const[:6])
if lin:
    sol = sp.linsolve(lin, *z)
    print("p=7: linear part over Q(th):", "INCONSISTENT" if sol == sp.EmptySet else sol)
