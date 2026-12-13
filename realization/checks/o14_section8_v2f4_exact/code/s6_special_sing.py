"""Step 6: write Singular scripts (characteristic 0) for the full direct system (13 equations, v2lib.py) with
b specialized: b = 6, 7, 8, and b a root of 17b^3 - 199b^2 + 96b + 3312 (kept as a variable with this equation).
Saturation by k (k-1) c Y (Y-c) through T * nz - 1 (b-10, b-11, b-12 are units here).
Each script prints the dimension of a standard basis over Q (exact; -1 means the ideal is the unit ideal,
i.e. no solution over C).  Usage: python3 s6_special_sing.py  -> spec_<name>.sing"""
import sympy as S
from v2lib import full_system, G, lam, X, Y, c, k, b

T = S.Symbol('T')
eqs = full_system()
nz = k * (k - 1) * c * Y * (Y - c)
g2, g3, g4, g5 = G[1:]
cub = 17 * b**3 - 199 * b**2 + 96 * b + 3312


def sing_poly(e, gens):
    p = S.Poly(S.expand(e), *gens, domain=S.QQ).clear_denoms(convert=True)[1]
    s = str(p.as_expr()).replace('**', '^')
    return s


for name, val in (('b6', 6), ('b7', 7), ('b8', 8), ('cubic', None)):
    if val is None:
        gens = (T, g2, g3, g4, g5, lam, X, Y, c, k, b)
        polys = list(eqs) + [cub]
    else:
        gens = (T, g2, g3, g4, g5, lam, X, Y, c, k)
        polys = [S.expand(e.subs(b, val)) for e in eqs]
    polys.append(S.expand(T * nz - 1))
    lines = [sing_poly(e, gens) for e in polys if S.expand(e) != 0]
    out = ['option(redSB);',
           'ring r = 0, (%s), dp;' % ','.join(map(str, gens)),
           'ideal I = ' + ',\n'.join(lines) + ';',
           'ideal J = std(I);',
           'print("case %s: dimension of the solution set over Q-bar (-1 = no solution):");' % name,
           'dim(J);',
           'print("size of standard basis:"); size(J);',
           'if (dim(J) >= 0) { print("elimination ideal in k (and b):"); ideal E = eliminate(J, T*g2*g3*g4*g5*lam*X*Y*c); E; }',
           'quit;']
    open('spec_%s.sing' % name, 'w').write('\n'.join(out) + '\n')
    print('wrote spec_%s.sing with %d polynomials' % (name, len(lines)))
