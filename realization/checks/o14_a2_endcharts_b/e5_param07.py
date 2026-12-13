"""Rational parametrization of the (7,4) tail curve of chart 0 F2 (I-alpha):
C = 6912a^4(a+1)^3 - 3168a^3(a+1)^2 b + 264a^2(a+1)(a+2) b^2 - 38a(a+1) b^3 + b^4.
With b = a(a+1)s, C/(a^4(a+1)^3) = a(s^4-38s^3+264s^2) + (s^4-38s^3+528s^2-3168s+6912), linear in a.
Writes specs/chart0_F2_tail2_param.json: shape f*(a(s), b(s)) times a power of the denominator, as a polynomial
in s (written in the variable 'a'), with the trivial curve b = 0 so that exact_family.jl uses it directly.
Points of C with a(a+1) = 0 are (0,0) (guard d != 0) and (-1,0); the latter is tested separately."""
import json
import sympy as sp
from e2_json import terms
a, b, s = sp.symbols('a b s')
spec = json.load(open('specs/chart0_F2_tail2.json'))
P = lambda T: sum(sp.Rational(int(n), int(d)) * a**i * b**j for i, j, n, d in T)
C = P(spec['curve'])
Cform = 6912*a**4*(a+1)**3 - 3168*a**3*(a+1)**2*b + 264*a**2*(a+1)*(a+2)*b**2 - 38*a*(a+1)*b**3 + b**4
print('C equals the factored form:', sp.expand(C - Cform) == 0)
num = -(s**4 - 38*s**3 + 528*s**2 - 3168*s + 6912); den = s**4 - 38*s**3 + 264*s**2
A = num / den; Bv = A * (A + 1) * s
print('C(a(s), b(s)) = 0:', sp.simplify(C.subs({a: A, b: Bv})) == 0)
fs = [P(T) for T in spec['fstar']]
sub = [sp.factor(sp.together(f.subs({a: A, b: Bv}))) for f in fs]
dens = [sp.denom(x) for x in sub]
L = sp.lcm_list(dens)
fsub = [sp.expand(sp.cancel(x * L)) for x in sub]
g = sp.gcd_list(fsub)
fsub = [sp.expand(sp.cancel(x / g)) for x in fsub]
print('shape degrees in s:', [sp.degree(x, s) for x in fsub], ' removed', sp.factor(g), ' denominator', sp.factor(L))
out = {'name': 'chart0_F2_tail2_param', 'fstar': [terms(x.subs(s, a)) for x in fsub], 'curve': [[0, 1, '1', '1']], 'swap': False}
json.dump(out, open('specs/chart0_F2_tail2_param.json', 'w'))
