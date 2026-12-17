"""Write an msolve input (prime field) for model.equations() with some variables fixed to rationals.
python3 gen_msolve.py OUT PRIME var=value [var=value ...] [--sat LIST] [--drop VAR,...]
Saturation: one extra variable zz with zz * prod(NONZERO) - 1.  Polynomials are fully expanded, without parentheses,
coefficients reduced modulo PRIME (project rule for msolve)."""
import sys, sympy as sp
from model import *
out, prime = sys.argv[1], int(sys.argv[2])
fix = {}
for arg in sys.argv[3:]:
    if '=' in arg:
        k, v = arg.split('='); fix[sp.Symbol(k)] = sp.Rational(v)
E = equations()
zz = sp.Symbol('zz')
E = [sp.expand(e.subs(fix)) for e in E]
prod = sp.Integer(1)
for f in NONZERO: prod *= f.subs(fix)
E.append(sp.expand(zz*prod-1))
vs = [v for v in VARS if v not in fix]+[zz]
def modp(e):
    P = sp.Poly(e, *vs)
    den = sp.ilcm(*[sp.Rational(c).q for c in P.coeffs()])
    terms = []
    for mon, c in P.terms():
        c = sp.Rational(c)*den; c = int(c) % prime
        if c == 0: continue
        m = '*'.join(('%s^%d' % (v, k) if k > 1 else str(v)) for v, k in zip(vs, mon) if k)
        terms.append(str(c) if not m else (m if c == 1 else '%d*%s' % (c, m)))
    s = '+'.join(terms) if terms else '0'
    assert '(' not in s and ')' not in s
    return s
with open(out, 'w') as f:
    f.write(','.join(map(str, vs))+'\n%d\n' % prime)
    f.write(',\n'.join(modp(e) for e in E)+'\n')
print('wrote', out, len(vs), 'variables', len(E), 'equations; fixed', fix)
