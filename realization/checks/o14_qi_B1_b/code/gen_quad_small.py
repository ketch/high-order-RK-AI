# Quadratic pencil, first pivot over the small factors g of the norm: add the relation r1(a) k + r0(a) = 0
# (Lambda = r0 + r1 k vanishes at every first-pivot point), reduced modulo g, to speed up the Groebner basis.
# It removes no point: Lambda lies in the ideal of the first-pivot system. Requires gcd(g, r1) = 1 (checked).
import sys, sympy as sp
sys.set_int_max_str_digits(0)
a = sp.Symbol('a')
r0c, r1c = [[sp.Rational(z.replace('//', '/')) for z in l.split()] for l in open('work/pencil_quad_r0r1.txt').read().splitlines()]
r0 = sp.Poly(list(reversed(r0c)), a); r1 = sp.Poly(list(reversed(r1c)), a)
base = open('code/pen_quad_rank2.sing').read(); base = base[:base.index('ideal I = KP + minor(M, 3);')]
for i, line in enumerate(open('work/pencil_quad_factors.txt').read().splitlines()):
    parts = line.split(); cf = [sp.Rational(z.replace('//', '/')) for z in parts[1:]]
    if len(cf) - 1 > 14: continue
    g = sp.Poly(list(reversed(cf)), a)
    assert sp.gcd(g, r1).degree() == 0, 'r1 shares a root with g'
    R0 = r0.rem(g); R1 = r1.rem(g)
    sing = lambda P: ' + '.join(f'({c})*a^{e}' for (e,), c in P.terms()) if not P.is_zero else '0'
    gs = sing(g); s0 = sing(R0); s1 = sing(R1)
    body = f'''ideal I = KP + ideal({gs}, ({s1})*k + ({s0}), Efull, P0s, Q0s);
I = sat1(I, ideal(gd0));
report(I, "first pivot over the norm factor of degree {g.degree()} (multiplicity {parts[0]}), with r1 k + r0 = 0, guards saturated");
I = sat1(I, Jrc);
report(I, "  ... after saturation by the opening-rank ideal");
quit;
'''
    open(f'code/pen_quad_piv0h{i}.sing', 'w').write(base + body)
    print('written', i, g.degree())
