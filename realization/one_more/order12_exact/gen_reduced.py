"""(--lastv8: put v8 last (eliminating variable). --sat2: also saturate by <q^2, JF> and <w1, F>.)
msolve input for the reduced linear-problem system at a fixed rational v6 (fiber of the curve over v6).
python3 gen_reduced.py OUT PRIME V6 [--q]   (--q: char 0, i.e. write rational/integer coefficients, prime line 0)
Unknowns v8, a, v10, d (+ zz for saturation).  Equations: the factor of E2 and of E3 that are not univariate in v8 or
a monomial, GA, GB (reduced.py), zz * (a d * all univariate factors in v8 found in E2, E3, f5) - 1."""
import sys, time, sympy as sp
from reduced import *
out, prime, V6 = sys.argv[1], int(sys.argv[2]), sp.Rational(sys.argv[3])
T0 = time.time()
B = build(V6)
spur = set()
def main_factor(e, keep_var):
    n, _ = sp.fraction(sp.together(e)); fl = sp.factor_list(sp.expand(n))[1]; main = sp.Integer(1)
    for f, m in fl:
        P = sp.Poly(f, v8, a, v10, d)
        if P.degree(keep_var) > 0: main *= f
        else:
            if P.degree(v8) > 0 and all(P.degree(x) == 0 for x in (a, v10, d)): spur.add(sp.Poly(f, v8).monic().as_expr())
    return sp.expand(main)
E2 = main_factor(B['E2'], a)
E3 = main_factor(B['E3'], v10)
f5 = sp.together(B['F'].subs(t, a*tau)); n5, d5 = sp.fraction(f5); P5 = sp.Poly(sp.expand(n5), tau); cs = P5.all_coeffs()
g = cs[0]
for c in cs[1:]: g = sp.gcd(g, c)
for f, m in sp.factor_list(g)[1]:
    P = sp.Poly(f, v8, a, v10, d)
    if P.degree(v8) > 0 and all(P.degree(x) == 0 for x in (a, v10, d)): spur.add(sp.Poly(f, v8).monic().as_expr())
cs = [sp.expand(sp.cancel(c/g)) for c in cs][::-1]
F = sum(c*a**(5-k)*t**k for k, c in enumerate(cs))
GA, GB, extra = pairing_eqs(F)
GA = sp.expand(sp.fraction(sp.together(GA))[0]); GB = sp.expand(sp.fraction(sp.together(GB))[0])
spur |= {v8, v8-1, v8-V6}
prod = a*d*cs[5]
if '--sat2' in sys.argv: prod *= sp.expand(sp.fraction(sp.together(extra[0]))[0])*sp.expand(sp.fraction(sp.together(extra[1]))[0])
for f in spur: prod *= f
zz = sp.Symbol('zz'); vs = [zz, a, v10, d, v8] if '--lastv8' in sys.argv else [v8, a, v10, d, zz]
E = [E2, E3, GA, GB, sp.expand(zz*prod-1)]
def fmt(e):
    P = sp.Poly(e, *vs)
    den = sp.ilcm(*[sp.Rational(c).q for c in P.coeffs()]); terms = []
    for mon, c in P.terms():
        c = int(sp.Rational(c)*den)
        if prime: c = c % prime
        if c == 0: continue
        m = '*'.join(('%s^%d' % (v, k) if k > 1 else str(v)) for v, k in zip(vs, mon) if k)
        cs_ = str(c)
        terms.append(cs_ if not m else (m if c == 1 else cs_+'*'+m))
    s_ = '+'.join(terms).replace('+-', '-')
    assert '(' not in s_ and ')' not in s_
    return s_
with open(out, 'w') as fo:
    fo.write(','.join(map(str, vs))+'\n%d\n' % prime)
    fo.write(',\n'.join(fmt(e) for e in E)+'\n')
print('wrote', out, 'v6 =', V6, 'degrees (v8,a,v10,d):', [[sp.Poly(e, *vs).degree(x) for x in (v8, a, v10, d)] for e in E[:4]], 'spurious factors:', len(spur), 'time %.1f' % (time.time()-T0))
