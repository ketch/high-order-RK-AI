"""Candidate factors from the exact plane curve. No determinant divisibility assumed."""
from pathlib import Path
import sympy as sp
import sys
k=sp.Symbol('k')
G13=(4050*k**4-17583*k**3+27814*k**2-18325*k+3850)*(276*k**9-1812*k**8+9561*k**7-46140*k**6+111855*k**5-91755*k**4-40014*k**3+71923*k**2-8444*k+1500)
G2=6*k**2-7*k-6
def check(file):
    with open(file) as f:
        assert next(f).strip()=='finite 2352 infinity 356'
        r={}
        for line in f:
            _,e,_,d,v=line.split()
            assert all(c in '0123456789+*^k' for c in v)
            r[int(e)]=sp.sympify(v.replace('^','**'))
        return r
for p,path in zip((1000003,1000033),sys.argv[1:]):
    r=check(path)
    for e,g in [(1,G13),(6,G2)]:
        a=sp.Poly(r[e],k,modulus=p);b=sp.Poly(g,k,modulus=p)
        q,t=a.div(b)
        assert t.is_zero and q.degree()==(0 if e==1 else 49)
        print(p,'exponent',e,'matched',b.degree(),'remaining degree',q.degree())

