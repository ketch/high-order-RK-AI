"""Height discovery, not a certificate. Each run probes the same 24 entries."""
import math, sys
import sympy as S
def primes(n):
    a=2**21
    for j in range(n):
        a=int(S.nextprime(a))
        assert a<3000000
        yield a
def compact(path):
    with open(path) as f:
        p,var,n,L=map(int,f.readline().split())
        assert var==0 and n==112 and L==2
        x=list(map(int,f.readline().split()))
        assert len(x)==112 and len(set(x))==112
        sig=[]
        a=[]
        for i in range(324):
            pos,d=map(int,f.readline().split())
            assert d==(53 if i<31 else 54)
            sig.append(pos)
            for j in range(d+1):
                v=f.readline()
                if i in (0,19,30,31,160,323) and j in (1,25):
                    row=v.split()
                    a.extend((int(row[1]),int(row[337])))
        assert len(a)==24 and not f.read().strip()
    print(p,*sig,*a)
def reconstruct(x,m):
    a,b=m,x
    u,v=0,1
    while 2*b*b>m:
        q,r=divmod(a,b)
        u,v=v,u-q*v
        a,b=b,r
    if 2*v*v>=m or math.gcd(b,v)!=1:return None
    return (b,v)
def probe(paths):
    rows=[]
    for f in paths:
        for line in open(f):
            t=list(map(int,line.split()))
            assert len(t)==349 and S.isprime(t[0])
            rows.append(t)
    assert len(rows)>0 and len({v[0] for v in rows})==len(rows)
    sig=rows[0][1:325];m=1
    x=[0]*24
    hold=min(len(rows)//5,8)
    for i,v in enumerate(rows):
        assert sig==v[1:325]
        if i+hold>=len(rows):break
        p=v[0];a=pow(m,-1,p)
        for j,b in enumerate(v[325:]):x[j]+=m*((b-x[j])*a%p)
        m*=p
    print("training primes",len(rows)-hold,"bits",m.bit_length(),"withheld",hold)
    if not hold:return
    good=[]
    for j,b in enumerate(x):
        r=reconstruct(b,m)
        if not r:continue
        u,v=r
        if all(v%s[0] and (s[325+j]*v-u)%s[0]==0 for s in rows[-hold:]):
            good.append((j,u.bit_length(),v.bit_length()))
    print("consistent nonzero probes, index / numerator bits / denominator bits",
          [t for t in good if t[1]])
    print("all consistent, including zero",len(good),"of",len(x))
if __name__=='__main__':
    cmd=sys.argv[1]
    if cmd=='primes':print(*primes(int(sys.argv[2])),sep='\n')
    elif cmd=='compact':compact(sys.argv[2])
    elif cmd=='probe':probe(sys.argv[2:])
    else:raise ValueError(cmd)

