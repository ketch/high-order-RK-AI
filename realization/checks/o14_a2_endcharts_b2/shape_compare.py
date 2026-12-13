"""Numerical sanity check [N]: at random points of the compact curve, f(k,u) is proportional to the chart shape
f*(a,b) of the previous checker (specs/chart*_..json 'fstar') at (a,b) = (k, phi(k,u))."""
import json, pickle, sympy as sp, mpmath as mp
k, u, a, b = sp.symbols('k u a b')
mp.mp.dps = 50
names = {1: 'chart1_F2_tail2', 2: 'chart2_F2_tail2', 3: 'chart3_F4_cons1'}
out = []
for i in (1, 2, 3):
    r = pickle.load(open('data/compact_chart%d.pkl' % i, 'rb'))
    dd = json.load(open('../o14_a2_endcharts_b/specs/%s.json' % names[i]))
    fst = [sum(sp.Rational(int(n), int(e)) * a**ii * b**jj for ii, jj, n, e in x) for x in dd['fstar']]
    worst = 0
    for k0 in (sp.Rational(3, 7), sp.Rational(-5, 11), sp.Rational(13, 5)):
        for u0 in sp.Poly(r['C'].subs(k, k0), u).nroots(n=40):
            f = [complex(sp.N(y.subs({k: k0, u: u0}), 40)) for y in r['f']]
            b0 = sp.N(r['phi'].subs({k: k0, u: u0}), 40)
            g = [complex(sp.N(y.subs({a: k0, b: b0}), 40)) for y in fst]
            # proportionality: 2x2 minors relative size
            import itertools
            nf = max(abs(x) for x in f); ng = max(abs(x) for x in g)
            m = max(abs(f[s] * g[t] - f[t] * g[s]) for s, t in itertools.combinations(range(5), 2)) / (nf * ng)
            worst = max(worst, m)
    out.append('chart %d: max relative 2x2 minor of [f(k,u), f*(k,phi)] over 21 points: %.2e' % (i, worst))
    print(out[-1], flush=True)
open('logs/shape_compare.log', 'w').write('\n'.join(out) + '\n')
