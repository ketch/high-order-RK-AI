"""Pencil loci (all flag-minor coefficients A_i, B_i vanish) of ordinary II-alpha F2 (chart 2) and ordinary
II-beta F2 (chart 3), from the opening definitions (a2lib.chart_data / cofactor, previous checker's copy of the
o14_branch2_b construction). Writes Singular input sing/pencil_chart{2,3}.sing (minimal associated primes over Q)."""
import sys, sympy as sp
from itertools import combinations
sys.path.insert(0, '../o14_a2_endcharts_b')
import a2lib
t, a, b, lam = a2lib.t, a2lib.a, a2lib.b, sp.Symbol('lam')
import os; os.makedirs('sing', exist_ok=True)
for i in (2, 3):
    rows, h, q, g = a2lib.chart(i)
    hp = a2lib.poly(h); qp = a2lib.poly(q)
    f = hp + lam * qp
    Mt = a2lib.mat([hp, qp, t * hp, t * qp, a2lib.J(f)], 6)
    mins = a2lib.minors(Mt, 5)
    gens = []
    for m in mins:
        m = sp.expand(m)
        P = sp.Poly(m, lam)
        assert P.degree() <= 1
        gens += [P.coeff_monomial(1), P.coeff_monomial(lam)]
    gens = [sp.expand(x) for x in gens if sp.expand(x) != 0]
    den = sp.ilcm(*[sp.fraction(sp.Rational(c))[1] for x in gens for c in sp.Poly(x, a, b).coeffs()])
    gens = [sp.expand(x * den) for x in gens]
    s = 'ring r = 0, (a,b), dp;\nLIB "primdec.lib";\nideal I = ' + ',\n'.join(str(x).replace('**', '^') for x in gens) + ';\n'
    s += 'list L = minAssGTZ(I);\nint n;\nfor (n = 1; n <= size(L); n++) { "COMPONENT"; n; L[n]; "dim"; dim(std(L[n])); }\n'
    s += 'quit;\n'
    open('sing/pencil_chart%d.sing' % i, 'w').write(s)
    print('chart', i, 'generators', len(gens), 'cofactor content', g)
