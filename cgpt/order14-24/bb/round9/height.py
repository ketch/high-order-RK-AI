"""Look for unusually short projective coordinates, including asymmetric ones."""
from math import gcd, lcm
import sys
import sympy as sp

def short(x,m):
    # Convergents to x/m. A large next quotient indicates a small product.
    a,b=m,x
    u,v=0,1
    if not b:return 0,1
    while b:
        q,r=divmod(a,b)
        if q>2**20 and gcd(b,v)==1:
            yield (b,v) if v>0 else (-b,-v)
        a,b,u,v=b,r,v,u-q*v

def recover(data,hold):
    m,x=1,0
    for p,r in data[:-hold]:
        x+=m*((r-x)*pow(m,-1,p)%p)
        m*=p
    if x==0:return (0,1) if all(not r for p,r in data) else None
    for a,b in short(x,m):
        if all(b%p and (r*b-a)%p==0 for p,r in data[-hold:]):return a,b
    return None

def main(files):
    T=[list(map(int,line.split())) for f in files for line in open(f)]
    assert len(T)>=5 and all(len(v)==349 and sp.isprime(v[0]) and v[1:325]==T[0][1:325] for v in T)
    assert len(set(v[0] for v in T))==len(T)
    hold=min(8,len(T)//5)
    print('primes',len(T),'held out',hold)
    for i in range(6):
        z=[v[325+4*i:329+4*i] for v in T]
        for h in [-1,0,1,2,3]:
            R=[]
            for v,w in zip(T,z):
                den=1 if h<0 else w[h]
                if den%v[0]:R.append((v[0],[t*pow(den,-1,v[0])%v[0] for t in w]))
            if len(R)<len(T)-hold:continue
            res=[recover([(p,t[j]) for p,t in R],hold) for j in range(4)]
            print('row',i,'divide by',h,'bits',[(a[0].bit_length(),a[1].bit_length()) if a else None for a in res])
            if all(res):break

if __name__=='__main__':
    if sys.argv[1]=='control':
        p=list(map(int,sp.primerange(2**21,2**21+20000)))[:1024]
        for a,b in [(2**2000+1,2**15000+5),(-2**15000+1,2**2000+27)]:
            g=gcd(a,b);a//=g;b//=g
            v=[(q,a*pow(b,-1,q)%q) for q in p if b%q]
            assert recover(v,8)==(a,b)
            v[-1]=(v[-1][0],v[-1][1]+1)
            assert recover(v,8) is None
        print('asymmetric 2000/15000 and reverse, two corruptions rejected')
    else:main(sys.argv[1:])

