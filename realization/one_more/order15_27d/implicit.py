"""Implicit equations of the closure of the family surface {v0 at scale s} (aa_family.py): msolve elimination input.
v_j = lam * p_j(tau, s), p = (-Cub s^4, (3tau+8) Q s^3, (-3tau-6) Q s^2, tau Q s, Q), Cub, Q times 576.  usage: python3 implicit.py CHAR"""
import sys, sympy as sp
char = int(sys.argv[1]); tau, s, lam = sp.symbols('tau s lam'); v = sp.symbols('v1:6')
Q = 176 + 120 * tau + 18 * tau**2; Cub = 576 + 560 * tau + 177 * tau**2 + 18 * tau**3
pj = [-Cub * s**4, (3 * tau + 8) * Q * s**3, (-3 * tau - 6) * Q * s**2, tau * Q * s, Q]
eqs = [sp.expand(v[j] - lam * pj[j]) for j in range(5)]
body = [str(e).replace('**', '^').replace(' ', '') for e in eqs]
open('tmp/impl_c%d.ms' % char, 'w').write('tau,s,lam,v1,v2,v3,v4,v5\n%d\n' % char + ',\n'.join(body) + '\n')
