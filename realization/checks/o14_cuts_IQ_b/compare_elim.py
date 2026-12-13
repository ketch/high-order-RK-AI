"""Compare the Singular eliminants on the line of seed SEED with my I and J4 on that line (logs/line_seedSEED.json).
usage: python3 compare_elim.py SEED PRIME|0 forms_log sigma_log
  forms eliminant (nodes G, c eliminated from P_G(c), D - cE, U - cV) should equal J4 * I (radical);
  Sigma eliminant (nodes G, c, Y+X, YX eliminated from the five physical equations, c != 0) should equal I."""
import json
import re
import sys
from fractions import Fraction
import sympy as sp

seed, p = int(sys.argv[1]), int(sys.argv[2])
d = json.load(open('logs/line_seed%d.json' % seed))
l = sp.Symbol('l')
I = sp.Poly(list(reversed([sp.Rational(Fraction(z).numerator, Fraction(z).denominator) for z in d['I']])), l)
J4 = sp.Poly(list(reversed([sp.Rational(Fraction(z).numerator, Fraction(z).denominator) for z in d['J4']])), l)


def read_elim(path):
    txt = open(path).read()
    m = re.search(r'E\[1\]=(.*?)(?:\n\S|\Z)', txt, re.S)
    if 'E[2]' in txt:
        print('    note: more than one generator in', path)
    expr = m.group(1).replace('\n', '').replace('^', '**')
    expr = re.sub(r'(\d)(l)', r'\1*\2', expr)
    expr = re.sub(r'l(\d+)', r'l**\1', expr)
    return sp.Poly(sp.sympify(expr), l)


for name, path, target in (('forms', sys.argv[3], I * J4), ('Sigma', sys.argv[4], I)):
    E = read_elim(path)
    if p:
        def red(P):
            P = sp.Poly(P.as_expr(), l)
            den = sp.ilcm(*[sp.denom(co) for co in P.coeffs()])
            assert den % p != 0
            return sp.Poly((P * den).as_expr(), l, modulus=p).monic()
        Ep, Tp = red(E), red(target)
        print('[M] p = %d, %s eliminant (degree %d) equals the monic reduction of %s (degree %d): %s'
              % (p, name, Ep.degree(), 'J4*I' if name == 'forms' else 'I', Tp.degree(), Ep == Tp))
    else:
        q = sp.cancel(E.as_expr() / target.as_expr())
        print('[X] over Q, %s eliminant (degree %d) / %s is a nonzero constant: %s'
              % (name, E.degree(), 'J4*I' if name == 'forms' else 'I', q.is_number and q != 0))
