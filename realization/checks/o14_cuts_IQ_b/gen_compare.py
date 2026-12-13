"""Compare Res(F,B)/Res(D,E)^3 (gen_coeff.py) with the Singular eliminant of the three generic forms, over Q."""
import json, re, sys
from fractions import Fraction
import sympy as sp
l = sp.Symbol('l')
for seed in sys.argv[1:]:
    Q = json.load(open('logs/gen_coeff_%s.json' % seed))['Q']
    Q = sp.Poly(list(reversed([sp.Rational(Fraction(z).numerator, Fraction(z).denominator) for z in Q])), l)
    txt = open('logs/gen_coeff_%s.log' % seed).read()
    assert 'E[2]' not in txt
    expr = re.search(r'E\[1\]=(.*)', txt, re.S).group(1).split('\n')[0]
    expr = re.sub(r'(\d)(l)', r'\1*\2', expr)
    expr = re.sub(r'l(\d+)', r'l**\1', expr)
    E = sp.Poly(sp.sympify(expr), l)
    q = sp.cancel(E.as_expr() / Q.as_expr())
    print('[X] seed %s: eliminant degree %d; Res(F,B)/Res(D,E)^3 = constant * eliminant: %s; squarefree: %s'
          % (seed, E.degree(), q.is_number and q != 0, sp.gcd(E, E.diff(l)).degree() == 0))
