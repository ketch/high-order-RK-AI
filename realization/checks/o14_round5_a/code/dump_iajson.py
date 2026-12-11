"""Dump the curve and scale polynomials of ia.json (ChatGPT's file, copy in src/) as integer/rational term lists."""
import json, sys
import sympy as sp
a,b,c=sp.symbols('a b c')
d=json.load(open(sys.argv[1]))
def P(s): return sp.Poly(sp.sympify(s.replace('^','**')),a,b)
C=P(d['curve'])
with open(sys.argv[2],'w') as out:
    for (i,j),v in C.terms(): out.write(f"{i} {j} {v}\n")
print('curve degrees', C.degree(a), C.degree(b), 'terms', len(C.terms()))
sc=d['scale_polynomials_ascending']
print('scale polys', len(sc), [len(r) for r in sc])
print(json.dumps(d['local_scalar_parameters']))
for k,row in enumerate(d['normalized_moments_n0_to_n6']): print('n',k,row)
