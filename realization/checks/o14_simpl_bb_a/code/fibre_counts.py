"""Positive control for the own scale equations: number of points of the guarded source
set with a prescribed value of one coordinate (c, x or y), modulo a prime, via msolve with
a saturation variable z (z*G - 1).  Expected (characteristic zero, items 236/240):
I-alpha (D,T,c) degrees (18,36,18); I-beta and II-alpha (a,D,c) degrees (54,90,72).
Usage: python3 fibre_counts.py STATE WHICH  (WHICH in c, x, y)."""
import sys, os, re, subprocess, random
import sympy as sp
from sources import derive, c

p = 1000003
st, which = sys.argv[1], sys.argv[2]
seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
random.seed(seed)
d = derive(st)
x, y = d['x'], d['y']
z = sp.Symbol('z')
P, Q = d['P'].as_expr(), d['Q'].as_expr()
if st == 'Ia':
    G = x * y * (x - 1) * (y - 1) * (x - y) * c
else:
    tn, td = d['tpair']
    excl = (2*x**2 - 6*x + 5) * (2*x - 5) if st == 'Ib' else (6*x**2 - 15*x + 10) * (x - 2)
    G = y * tn.as_expr() * td.as_expr() * x * (x - 1) * excl * c
val = random.randrange(2, p - 1)
var = {'c': c, 'x': x, 'y': y}[which]
eqs = [P.subs(var, val), Q.subs(var, val), z * G.subs(var, val) - 1]
vs = [v for v in (x, y, c) if v != var] + [z]

def fmt(e):
    poly = sp.Poly(sp.expand(e), *vs)
    den = sp.ilcm(*[sp.fraction(co)[1] for co in poly.coeffs()])
    poly = sp.Poly(sp.expand(e * den), *vs)
    terms = []
    for mon, co in poly.terms():
        co = int(co) % p
        if co == 0:
            continue
        t = [str(co)] + [f'{v}^{k}' for v, k in zip(vs, mon) if k > 0]
        terms.append('*'.join(t))
    s_ = '+'.join(terms)
    assert '(' not in s_ and ')' not in s_
    return s_

work = os.environ.get('WORK', '/private/tmp/claude-503/s/149840374497/scratchpad')
fin = os.path.join(work, f'fc_{st}_{which}_{seed}.ms')
fout = fin + '.out'
with open(fin, 'w') as fh:
    fh.write(','.join(str(v) for v in vs) + '\n' + str(p) + '\n' + ',\n'.join(fmt(e) for e in eqs) + '\n')
r = subprocess.run(['msolve', '-f', fin, '-o', fout, '-t', '1'], capture_output=True, text=True, timeout=300)
txt = open(fout).read()
m = re.match(r'\s*\[0,\s*\[(\d+),\s*(\d+),\s*(\d+),', txt)
print(f'{st}: prescribed {var} = {val} mod {p}: msolve dimension flag/degree:', txt[:60].replace('\n', ' '),
      '-> count', m.group(3) if m else 'UNPARSED')
