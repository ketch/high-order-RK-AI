"""msolve inputs for the self-pair system (selfpair.py): the five distinct quadrics, dehomogenized v_i = 1 (five charts)."""
import sys, pickle, sympy as sp
v = sp.symbols('v1:6'); P = [sp.sympify(s) for s in pickle.load(open('tmp/selfpair_polys.pkl', 'rb'))]
P = [P[0]] + P[2:]                     # P[1] = P[0] (B(to,o) = B(o,o)/2)
char = int(sys.argv[1]) if len(sys.argv) > 1 else 0
for i in range(5):
    others = [x for j, x in enumerate(v) if j != i]
    polys = [sp.expand(p.subs(v[i], 1)) for p in P]
    body = [str(p).replace('**', '^').replace(' ', '') for p in polys]
    for b in body: assert '(' not in b and ')' not in b
    open('tmp/self_chart%d_c%d.ms' % (i + 1, char), 'w').write(','.join(map(str, others)) + '\n%d\n' % char + ',\n'.join(body) + '\n')
