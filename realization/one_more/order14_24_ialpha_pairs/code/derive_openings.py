"""Necessary opening tests for the opposite stage-nine functional (order 14, 24 stages, B-B pairs).

Derived here from the opening data of cgpt/order14-24/README.md Section 3 [Q] (checked in
realization/checks/o14_casesplit_b, item 5):
  opening I:  F(h) = h'(1) + d h'(0)               (d a free parameter)
  opening II: F(h) = h(k) - a h(1), a = k^3 (6k^2 - 15k + 10),  k = c'_6/c'_4 not in {0, 1}
  alpha: N(J h) = lam F(h) for h in V_5 = span(t, ..., t^5)
  beta:  N((t - x) h) = lam F(h) for h in V_5, and N(J^2 q) = 0, q = t^2 (t-1)^2 in opening I
Normalized moments v_j = N(t^j) (unit opening scale c'_4 = 1); physical moments m_j = c^j v_j up to a common
factor (c = c'_4 != 0).  The v_j are obtained here directly from these identities, and the space of ALL
polynomial relations among m_2..m_6 that are homogeneous of degree deg (2, 3, 4) with fixed index sum is
computed as a nullspace over Q.  Such a relation vanishes on every physical moment vector of the state (any
scale c, any common factor lam, any value of the free parameters), so each is a necessary condition.
Output: the JSON file named in argv[1]; log on stdout.
"""
import itertools, json, sys
from pathlib import Path
import sympy as sp

t, x, k, d, lam = sp.symbols('t x k d lam')
J = lambda h: sp.integrate(h, (t, 0, t))

FI = lambda h: sp.diff(h, t).subs(t, 1) + d * sp.diff(h, t).subs(t, 0)
aII = k**3 * (6 * k**2 - 15 * k + 10)
FII = lambda h: h.subs(t, k) - aII * h.subs(t, 1)

# ---- alpha states: N(t^j) = N(J(j t^{j-1})) = lam F(j t^{j-1}), j = 2..6 (h = j t^{j-1} in V_5)  [P]
def moments_alpha(F):
    return {j: sp.expand(lam * F(j * t**(j - 1))) for j in range(2, 7)}
vIa = moments_alpha(FI)
vIIa = moments_alpha(FII)
print('I-alpha  v_j:', {j: sp.factor(vIa[j]) for j in vIa})
print('II-alpha v_j:', {j: sp.factor(vIIa[j]) for j in vIIa})

# ---- I-beta: N((t-x) t^i) = lam F(t^i), i = 2..5, gives v_{i+1} = x v_i + i lam (F(t^i) = i for i >= 2;
# i = 1 involves only v_1 and the free d).  N(J^2 q) = 0 is one more linear equation L(v_2, lam) = 0.  [P]
qI = t**2 * (t - 1)**2
J2q = sp.Poly(sp.expand(J(J(qI))), t)
print('I-beta: 60 J^2 q =', sp.expand(60 * J2q.as_expr()))
v2s, Hs = sp.symbols('v2s Hs')
vb = {2: v2s}
for i in range(2, 6):
    assert sp.expand(FI(t**i)) == i
    vb[i + 1] = sp.expand(x * vb[i] + i * Hs)
Lform = sp.expand(sum(J2q.coeff_monomial(t**j) * vb[j] for j in range(2, 7)))
LP = sp.Poly(Lform, v2s, Hs).coeff_monomial(v2s)
LD = sp.Poly(Lform, v2s, Hs).coeff_monomial(Hs)
g = sp.gcd(sp.Poly(LP, x), sp.Poly(LD, x))
print('[X] I-beta: L = LP(x) v_2 + LD(x) lam, LP =', sp.factor(LP), ', LD =', sp.factor(LD), ', gcd =', g.as_expr())
assert g.degree() == 0   # so at every x the solutions are (v_2, lam) ~ (LD, -LP), never both zero
vIb = {j: sp.expand(vb[j].subs({v2s: LD * lam, Hs: -LP * lam})) for j in range(2, 7)}

def relations(vfun, params, label, degs=(2, 3, 4)):
    """All relations among v_2..v_6 homogeneous of degree deg with fixed index sum (exponent vectors over
    (v2..v6)); vfun[j] polynomial in params."""
    res = []
    for deg in degs:
        monos = [e for e in itertools.product(range(deg + 1), repeat=5) if sum(e) == deg]
        bysum = {}
        for e in monos:
            bysum.setdefault(sum((j + 2) * e[j] for j in range(5)), []).append(e)
        for s, es in sorted(bysum.items()):
            polys = [sp.Poly(sp.expand(sp.prod([vfun[j + 2]**e[j] for j in range(5)])), *params) for e in es]
            keys = sorted(set().union(*[set(pp.as_dict().keys()) for pp in polys]))
            M = sp.Matrix([[pp.as_dict().get(kk, 0) for pp in polys] for kk in keys])
            for vec in M.nullspace():
                den = sp.ilcm(*[sp.fraction(z)[1] for z in vec])
                vec = [int(z * den) for z in vec]
                gg = sp.igcd(*[z for z in vec if z != 0])
                res.append({'degree': deg, 'index_sum': s,
                            'terms': [[list(es[i]), vec[i] // gg] for i in range(len(es)) if vec[i] != 0]})
    print(label, ': relations (degree, index sum, #terms):', [(r['degree'], r['index_sum'], len(r['terms'])) for r in res])
    return res

relIa = relations(vIa, (lam, d), 'I-alpha')
relIb = relations(vIb, (lam, x), 'I-beta')
relIIa = relations(vIIa, (lam, k), 'II-alpha')

def evalrel(rel, vm):
    return sp.expand(sum(c * sp.prod([vm[j + 2]**e[j] for j in range(5)]) for e, c in rel['terms']))
for lab, rels, vm in (('Ia', relIa, vIa), ('Ib', relIb, vIb), ('IIa', relIIa, vIIa)):
    assert all(evalrel(r, vm) == 0 for r in rels)
    # physical scale: v_j -> c^j v_j multiplies each relation by c^(index sum)
    c = sp.Symbol('c')
    vmc = {j: c**j * vm[j] for j in vm}
    assert all(evalrel(r, vmc) == 0 for r in rels)
print('[X] every relation vanishes on the normalized and on the physically scaled family')

# ---- the table identities of README Section 3 lie in these spaces [X]
table = {
    'Ib': [[(-20, (0, 0, 3, 0, 0)), (44, (0, 1, 1, 1, 0)), (-26, (0, 2, 0, 0, 1)), (-27, (1, 0, 0, 2, 0)), (29, (1, 0, 1, 0, 1))],
           [(-87, (0, 0, 2, 2, 0)), (125, (0, 0, 3, 0, 1)), (116, (0, 1, 0, 3, 0)), (-188, (0, 1, 1, 1, 1)), (32, (0, 2, 0, 0, 2)), (2, (1, 0, 0, 2, 1))]],
    'IIa': [[(-675, (0, 0, 3, 0, 0)), (1440, (0, 1, 1, 1, 0)), (-800, (0, 2, 0, 0, 1)), (-864, (1, 0, 0, 2, 0)), (900, (1, 0, 1, 0, 1))],
            [(-4725, (0, 0, 2, 2, 0)), (7200, (0, 0, 3, 0, 1)), (6480, (0, 1, 0, 3, 0)), (-11160, (0, 1, 1, 1, 1)), (2000, (0, 2, 0, 0, 2)), (216, (1, 0, 0, 2, 1))]],
}
for st, vm in (('Ib', vIb), ('IIa', vIIa)):
    for idn in table[st]:
        val = sp.expand(sum(cf * sp.prod([vm[j + 2]**e[j] for j in range(5)]) for cf, e in idn))
        print('[X] README Section 3 identity for', st, 'of degree', sum(idn[0][1]), 'vanishes on the family:', val == 0)
        assert val == 0
m = sp.symbols('m2:7')
mu = [m[i] / (i + 2) for i in range(5)]
hank = sp.Matrix([[mu[0], mu[1], mu[2]], [mu[1], mu[2], mu[3]], [mu[2], mu[3], mu[4]]]).det()
cub = sum(cf * sp.prod([m[j]**e[j] for j in range(5)]) for cf, e in table['IIa'][0])
print('[X] II-alpha table cubic = 43200 * Hankel determinant of m_j / j (j = 2..6):', sp.expand(cub - 43200 * hank) == 0)
# I-alpha: the three 2x2 minors of the Hankel matrix of e_j = m_j / (j(j-1)), j = 3..6, are in the span
e = {j: m[j - 2] / (j * (j - 1)) for j in range(3, 7)}
for mi in (e[3] * e[5] - e[4]**2, e[4] * e[6] - e[5]**2, e[3] * e[6] - e[4] * e[5]):
    assert sp.expand(mi.subs({m[j - 2]: vIa[j] for j in range(2, 7)})) == 0
print('[X] I-alpha Hankel minors of m_j/(j(j-1)), j = 3..6, vanish on the family')

out = {'Ia': relIa, 'Ib': relIb, 'IIa': relIIa,
       'note': 'relations among m_2..m_6: exponent vectors over (m2, m3, m4, m5, m6); each vanishes on every physical moment vector of the state'}
Path(sys.argv[1]).write_text(json.dumps(out))
print('written', sys.argv[1])
