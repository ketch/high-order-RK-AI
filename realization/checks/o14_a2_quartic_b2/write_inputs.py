"""Write the eleven generators (primitive integer polynomials) for Singular/msolve."""
import sympy as sp
from forms import *
fs = system()
gens11 = [primitive_integer(F, GENS) for F in fs] + [u * q[3] * r[3] - 1]
names = ['q2', 'q3', 'q4', 'r2', 'r3', 'r4', 'w', 'G', 'H', 'u']
def s(F):
    x = str(sp.expand(F)).replace('**', '^')
    assert '(' not in x and ')' not in x
    return x
with open('gens11.txt', 'w') as fh:
    for F in gens11:
        fh.write(s(F) + '\n')
print('wrote', len(gens11), 'generators; max |coef| =',
      max(abs(int(c)) for F in gens11 for c in sp.Poly(F, *GENS).coeffs()))
