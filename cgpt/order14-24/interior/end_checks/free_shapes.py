"""On the exceptional (3,3) curve the whole opening plane has a common quartic."""
from rational import *
from shapes import stage,mulnode,tail_test
from discriminant import disc
from algebra import dot,grid_norm,jj
from norms import norm_factors
from math import factorial

def interpolate(samples):
    # Forward differences, with nodes 1,2,... . Every operation is rational.
    result=[pol(0) for _ in samples]
    basis=[pol(1)]
    for j in range(len(samples)):
        coefficient=samples[0]/pol(factorial(j))
        for i,y in enumerate(basis):result[i]+=coefficient*y
        samples=[v-u for u,v in zip(samples,samples[1:])]
        basis=[v-(j+1)*u for v,u in zip([pol(0)]+basis,basis+[pol(0)])]
    while result and not result[-1]:result.pop()
    return result

def value_at(v,z):
    out=pol(0)
    for u in reversed(v):out=out*z+u
    return out

def inputs():
    h,_,_,N,_=stage('IIb')
    q=[pol(1)]
    for s in [1,a,b]:q=mulnode(q,s)
    C,=[w for w in dot(q,N).gcd(dot(jj(q),N)).factors() if w.deg()==(3,3)]
    assert all(not (z-v) for z,v in zip(h,mulnode(q,Fraction(1,2))))
    F=[a**j-a**3*(6*a*a-15*a+10) for j in range(1,6)]
    assert not dot(F,q)
    keep=[];tails=[]
    for z in range(1,62):
        f=mulnode(q,pol(z));M=cof(qcols(f))
        raw=disc([v*k for v,k in zip(M,K)])
        # Exact bivariate division. Symmetry will give the same power of z.
        scaled=raw/((a*b*pol(z))**10)
        if z<=51:keep.append(scaled)
        elif z==52:D=interpolate(keep)
        if z>=52:assert not (value_at(D,z)-scaled)
        if z<=6:tails.append(tail_test(f,q)/(a*b*pol(z)**2))
    T=interpolate(tails)
    assert len(T)==4
    print('[X] free quartic plane, tail cubic and scale discriminant',len(T)-1,len(D)-1,flush=True)
    return C,T,D
def projected():
    C,T,D=inputs();R=grid_norm(T,D)
    print('[X] projection to the opening pair',R.deg(),flush=True)
    for z in [a,b]:
        while not R.rem(z):R=R/z
    facs=norm_factors(C,R)
    print('[X] free-curve projection',[(str(L) if L.deg()[0]<5 else L.deg()[0],e) for L,e in facs],flush=True)
    from records import record
    for L,e in facs:record('free-cubic','k',factor=str(L),multiplicity=e)
    return C,T,D,R,facs
