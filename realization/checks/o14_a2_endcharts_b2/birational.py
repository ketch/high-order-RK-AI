"""Exact check that (k,u) -> (a,b) = (k, phi(k,u)) maps the compact curve C_ku onto the chart curve C_ab of the
previous checker (specs/chart{1,2,3}...json there), and that both curves have degree 7 over the k-line (so the map
is birational: deg(k on C_ku) = deg(k on C_ab) * deg(map))."""
import json, pickle, sympy as sp
k, u, a, b = sp.symbols('k u a b')
names = {1: 'chart1_F2_tail2', 2: 'chart2_F2_tail2', 3: 'chart3_F4_cons1'}
out = []
for i in (1, 2, 3):
    r = pickle.load(open('data/compact_chart%d.pkl' % i, 'rb'))
    dd = json.load(open('../o14_a2_endcharts_b/specs/%s.json' % names[i]))
    assert not dd.get('swap', False)
    Cab = sum(sp.Rational(int(n), int(e)) * a**ii * b**jj for ii, jj, n, e in dd['curve'])
    C = r['C']; phi = r['phi']
    num = sp.numer(sp.together(Cab.subs({a: k, b: phi})))
    q, rem = sp.div(sp.Poly(num, k, u), sp.Poly(C, k, u))
    irr = len(sp.factor_list(C)[1]) == 1 and sp.factor_list(C)[1][0][1] == 1
    irr_ab = len(sp.factor_list(Cab)[1]) == 1
    out.append('chart %d: C_ab bidegree %s, C_ku bidegree %s, C_ku irreducible over Q: %s, C_ab irreducible: %s; '
               'C_ab(k, phi(k,u)) divisible by C_ku: %s' % (i, sp.Poly(Cab, a, b).degree_list(),
               sp.Poly(C, k, u).degree_list(), irr, irr_ab, rem.is_zero))
    out.append('   phi = %s' % (phi if len(str(phi)) < 300 else str(phi)[:300] + '...'))
    print(out[-2]); print(out[-1])
open('logs/birational.log', 'w').write('\n'.join(out) + '\n')
