"""realroots.py CASE: all complex solutions of a case of sos_test.py (lex Groebner basis + numerical roots), and how many are real"""
import sys, os
import sympy as sp
sys.argv = sys.argv[:2]
from sos_test import case
xs, gs = case(sys.argv[1])
G = sp.groebner(gs, *xs, order='lex')
print('# lex Groebner basis:', len(G.exprs), 'polynomials; last one has degree', sp.Poly(G.exprs[-1], xs[-1]).degree())
sols = sp.solve_poly_system(gs, *xs)
nreal = 0
for s in sols:
    v = [complex(sp.N(x, 30)) for x in s]; re = all(abs(z.imag) < 1e-20 for z in v); nreal += re
    print('  ', ['%.6g%+.6gi' % (z.real, z.imag) for z in v], 'real' if re else '')
print('# solutions %d, real %d' % (len(sols), nreal))
