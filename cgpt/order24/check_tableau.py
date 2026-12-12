"""Evaluate the exported arithmetic circuit independently of its constructor."""
from pathlib import Path
from fractions import Fraction
import gzip
import json
import os
import sys

here = Path(__file__).resolve().parent
data = json.loads(gzip.decompress((here/'s74-p24-exact.json.gz').read_bytes()))
assert len(data['b']) == len(data['A']) == 74
assert all(len(row) == i for i,row in enumerate(data['A']))
mode = sys.argv[1]
if mode == 'real':
    import mpmath as mp
    mp.mp.dps = 450
    theta = mp.sqrt(3) + mp.sqrt((7+2*mp.sqrt(7))/21)
    def rational(s):
        n, _, d = s.partition('/')
        return mp.mpf(n)/mp.mpf(d or '1')
    def reduce(x): return x
    def divide(x,y): return x/y
else:
    p,theta = [(2147483579,2035304346),(2147483399,1842664286)][int(mode)]
    assert (441*theta**8-5880*theta**6+25816*theta**4-42784*theta**2+21904)%p == 0
    def rational(s):
        v=Fraction(s)
        return v.numerator*pow(v.denominator,-1,p)%p
    def reduce(x): return x%p
    def divide(x,y): return x*pow(y,-1,p)%p
vals = []
for op,*args in data['nodes']:
    if op == 'K':
        v=0
        for s in reversed(args): v=reduce(v*theta+rational(s))
    else:
        x,y=(vals[i] for i in args)
        if op=='+': v=x+y
        elif op=='-': v=x-y
        elif op=='*': v=x*y
        elif op=='/': v=divide(x,y)
        else: raise ValueError(op)
    vals.append(reduce(v))
A=[[vals[j] for j in row]+[0]*(74-i) for i,row in enumerate(data['A'])]
b=[vals[j] for j in data['b']]
if mode=='real':
    coeff={f'a {i+1} {j+1}':y for i,row in enumerate(A) for j,y in enumerate(row)}
    coeff.update({f'b {i+1}':v for i,v in enumerate(b)})
    rounded={}
    for line in (here/'s74-p24.txt').read_text().splitlines():  # s74-p24.txt removed 2026-12-12; see realization/cleanup/METHODS.md
        if line and not line.startswith('#'):
            key,value=line.rsplit(' ',1)
            rounded[key]=mp.mpf(value)
    assert rounded.keys() <= coeff.keys()
    err=max(abs(v-rounded.get(k,0))/max(1,abs(v)) for k,v in coeff.items())
    print('Real embedding, maximum scaled decimal-tableau difference',mp.nstr(err,5),flush=True)
    assert err < mp.mpf('1e-148')
else:
    import numpy as np
    os.environ['NLP']=str(p)
    sys.path.insert(0,str(here.parent))
    from check_forest_order import check
    failed=check(np.array(A,np.int64),np.array(b,np.int64),25)
    print('Homogeneous forest spans, prime',p,'first failing order',failed,flush=True)
    assert failed==25
    from math import factorial
    v=[1]*74
    for k in range(1,26):
        defect=(factorial(k)*sum(u*w for u,w in zip(b,v))-1)%p
        if k<=24: assert defect==0
        v=[sum(u*w for u,w in zip(row,v))%p for row in A]
    print('Normalized order-25 chain defect',defect,flush=True)
