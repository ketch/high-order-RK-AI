"""Discover candidate finite content. Certify only via the separate proof logs."""
from math import gcd, lcm, prod
from pathlib import Path
import sys
import sympy as sp

def reconstruct(x,m):
    a,b = m,x
    u,v = 0,1
    while 2*b*b>m:
        q,r = divmod(a,b)
        a,b,u,v=b,r,v,u-q*v
    if 2*v*v>=m or gcd(b,v)!=1: raise ValueError('need more primes')
    return b,v

def discover(paths,small=False):
    inputs = []
    for path in paths:
        f=iter(Path(path).read_text().splitlines())
        p,n=map(int,next(f).split())
        assert sp.isprime(p)
        row={}
        for line in f:
            e,l,*c=map(int,line.split())
            assert e not in row and len(c)==l and c[-1]==1 and min(c)>=0 and max(c)<p
            row[e]=c
        assert len(row)==n and sum(e*(len(c)-1) for e,c in row.items())==(1 if small else 2352)
        inputs.append((p,row))
    assert len(inputs)>=3 and len(set(p for p,_ in inputs))==len(inputs)
    signature={e:len(c) for e,c in inputs[0][1].items()}
    for p,r in inputs: assert {e:len(c) for e,c in r.items()}==signature
    polys=[];k=sp.Symbol('k')
    for e,L in sorted(signature.items()):
        v=[0]*L;m=1
        for p,r in inputs[:-1]:
            iv=pow(m,-1,p)
            for i,a in enumerate(r[e]): v[i]+=m*((a-v[i])*iv%p)
            m*=p
        coeff=[reconstruct(x,m) for x in v]
        d=lcm(*(b for a,b in coeff))
        v=[a*(d//b) for a,b in coeff]
        p,r=inputs[-1]
        assert d%p and all((a-d*t)%p==0 for a,t in zip(v,r[e]))
        g=sp.Poly.from_list(v[::-1],k,domain=sp.ZZ)
        for f,mul in g.factor_list()[1]:
            assert mul==1
            polys.append((e,list(reversed(f.all_coeffs()))))
    print(len(polys))
    for e,c in polys:print(e,len(c),*c)

def verify(paths,n):
    results=[{} for _ in range(n+1)]
    for path in paths:
        for line in Path(path).read_text().splitlines():
            tag,p,y,b,e=line.split()
            assert tag=='PASS'
            p,y,b,e=map(int,(p,y,b,e))
            assert 0<=y<=n and sp.isprime(p) and p not in results[y]
            results[y][p]=b+e
    for y,d in enumerate(results):
        assert len(set(d.values()))==1,(y,len(d))
        bits=next(iter(d.values()))
        # Sufficient lower bound on log2(product). No large product needed.
        available=sum(p.bit_length()-1 for p in d)
        assert available>bits+1,(y,bits,available)
    print('exact content tests passed',n+1,'slices')

if __name__=='__main__':
    mode=sys.argv[1]
    if mode.startswith('discover'):discover(sys.argv[2:],mode.endswith('4'))
    elif mode.startswith('verify'):verify(sys.argv[2:],4 if mode.endswith('4') else 324)
    else:raise ValueError(mode)

