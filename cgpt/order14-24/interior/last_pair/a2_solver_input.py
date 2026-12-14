"""Generate msolve inputs for the one- and two-common-quartic A2 systems."""
import argparse
from itertools import product
from pathlib import Path
import json
from sympy import symbols, Poly, prod


def run(mode,p,guard):
    data=json.loads(Path(__file__).with_name('quartic-tensors.json').read_text())
    both=mode=='both'
    t=data['two_quartics' if both else 'one_quartic']
    w,G,H,u=symbols('w G H u')
    q=(1,)+symbols('q2 q3 q4')
    g=(1,)+symbols('g2 g3 g4' if both else 'g2 g3 g4 g5')
    v=(w,G,H) if both else (w,G)
    variables=q[1:]+g[1:]+v+(u,)
    equations=[]
    for form in t['integer_bilinear_forms']:
        equations.append(sum(c*q[i]*g[j]*prod(x**d for x,d in zip(v,k))
                             for j,row in enumerate(form) for i,entry in enumerate(row)
                             for k,c in zip(t['monomial_exponents'],entry) if c))
    nonzero=q[-1]*g[-1]
    if guard=='middle':
        nonzero*=w*(1-w)*G
    equations.append(u*nonzero-1)
    print(','.join(map(str,variables)))
    print(p)
    for j,f in enumerate(equations):
        poly=Poly(f,*variables,modulus=p) if p else Poly(f,*variables)
        # Always reduce coefficients to small signed representatives over a prime field.
        print(str(poly.as_expr()).replace('**','^').replace(' ','')+(',' if j+1<len(equations) else ''))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode',choices=('mixed','both'))
    parser.add_argument('prime',type=int)
    parser.add_argument('guard',choices=('outer','middle'))
    arg=parser.parse_args()
    run(arg.mode,arg.prime,arg.guard)
