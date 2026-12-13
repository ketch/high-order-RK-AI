"""Tasks 2-3 (universal part): the scale discriminant as a form in the five shape coordinates.

 * raw signed cofactors m_0..m_6 of Q_2(v) (v generic, five free coordinates), their orders in
   v1 and v5, and the divisibility of the binary sextic discriminant D(v) by v1^10 v5^5;
 * deg D = 60, so D_* = D / (v1^10 v5^5) has degree 45;
 * the flag weights e_I: (a) rigorous lower bound min over discriminant monomials prod a_i^{e_i}
   of sum e_i * ord_I(m_i) minus 10[1 in I] + 5[5 in I] (ord_I = least I-weight of a monomial
   of the fully expanded cofactor); (b) the exact generic order of D(eps^{1_I} u) in eps at
   random rational u (equals the least weight of the expanded D unless the initial form vanishes
   at u), minus the same correction.
"""
import random
from itertools import combinations
import sympy as sp
from common import Q2cols, signed_normal, KCOEF

t, eps = sp.symbols('t eps')
V = sp.symbols('v1:6')
f = sum(V[i] * t**(i + 1) for i in range(5))
m = signed_normal(Q2cols(f, t), t)
m = [sp.expand(x) for x in m]
print('cofactor total degrees:', [sp.Poly(x, *V).total_degree() for x in m])


def ordI(p, I):
    P = sp.Poly(p, *V)
    return min(sum(mon[i - 1] for i in I) for mon in P.monoms())


print('v1-orders of m_i:', [ordI(x, [1]) for x in m])
print('v5-orders of m_i:', [ordI(x, [5]) for x in m])
a = sp.symbols('a0:7')
c = sp.symbols('c')
disc = sp.Poly(sp.discriminant(sum(a[i] * c**i for i in range(7)), c), *a)
mons = disc.monoms()
print('generic sextic discriminant: %d monomials; all of degree 10: %s; index weight 30: %s' % (
    len(mons), all(sum(e) == 10 for e in mons), all(sum(i * e[i] for i in range(7)) == 30 for e in mons)))
bound1 = min(sum(e[i] * ordI(m[i], [1]) for i in range(7)) for e in mons)
bound5 = min(sum(e[i] * ordI(m[i], [5]) for i in range(7)) for e in mons)
print('lower bound for ord_v1 D: %d, for ord_v5 D: %d' % (bound1, bound5))

random.seed(7)


def exact_order(I, trials=2):
    best = None
    for _ in range(trials):
        u = [sp.Rational(random.randint(1, 50), random.randint(1, 7)) * random.choice([-1, 1]) for _ in range(5)]
        sub = {V[i]: u[i] * (eps if (i + 1) in I else 1) for i in range(5)}
        coeffs = [sp.expand(KCOEF[i] * m[i].subs(sub)) for i in range(7)]
        D = sp.expand(sp.discriminant(sum(coeffs[i] * c**i for i in range(7)), c))
        o = min(mm[0] for mm in sp.Poly(D, eps).monoms())
        best = o if best is None else min(best, o)
    return best


# exact degree of D: evaluate along a random line v = u0 + s*u1? use homogeneity: D(s*u) = s^60 D(u)
u = [sp.Integer(random.randint(1, 9)) for _ in range(5)]
s = sp.symbols('s')
coeffs = [sp.expand(KCOEF[i] * m[i].subs({V[j]: s * u[j] for j in range(5)})) for i in range(7)]
D = sp.Poly(sp.expand(sp.discriminant(sum(coeffs[i] * c**i for i in range(7)), c)), s)
print('D(s u) is s^%s times a constant (degree 60 form): %s' % (D.degree(), len(D.monoms()) == 1))

table = {}
for r in range(1, 6):
    for I in combinations(range(1, 6), r):
        corr = 10 * (1 in I) + 5 * (5 in I)
        lb = min(sum(e[i] * ordI(m[i], I) for i in range(7)) for e in mons) - corr
        ex = exact_order(I) - corr
        table[I] = (lb, ex)
        print('I=%-12s lower bound e_I=%3d   generic order at random points=%3d' % (''.join(map(str, I)), lb, ex))
