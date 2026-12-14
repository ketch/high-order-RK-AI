"""A one-variable necessary ordinary II-beta F2 prefix test in seven physical moments."""
from rational import *
from algebra import jj,tt,pad,cof,dot
from functools import reduce
def equations(S0,node=a):
    # The variable a is the physical stage-ten node G.
    S0=list(map(pol,S0))
    H=[z-node*v for v,z in zip(S0,S0[1:])]
    P=cof([H[i:i+4] for i in range(3)])
    # P is indexed from power zero. t*P is indexed from power one.
    D,E=2*dot(S0,jj(jj(tt(P)))),dot(S0,jj(jj(P)))
    U,V=2*dot(H,jj(tt(P))),dot(H,jj(P))
    def homog(z,d):return sum((v*z**i*d**(3-i) for i,v in enumerate(P)),pol(0))
    eq=[D*V-E*U,homog(D,E),homog(U,V)]
    return P,eq,(D,E,U,V)
def opposite_moments(f,w,p):
    # In the opposite coordinate its dual sextic is (t-(1-w))*f.
    u=[t-(1-w)*q for t,q in zip([0]+f,f+[0])]
    return [sum(z*factorial(i)*factorial(j)*pow(factorial(i+j+1),-1,p)
                for j,z in enumerate(u,1))%p for i in range(1,8)]

def projective_test(moments,p):
    _,eq,_=equations(moments)
    un=[polynomial(at_a(pol(str(z).replace('a','b')),0,p),p) for z in eq]
    return [v.degree() for v in un],un[0].gcd(un[1]).degree(),reduce(lambda s,t:s.gcd(t),un).degree()

def control():
    from shapes import stage,regular
    k,x,G,p=2,339,566,1009
    f=[value(v,k,x,p) for v in regular('IIb','F2')[4][2]]
    y=compact(cols(f,p),p)[0]
    P,eq,cc=equations(y);at=lambda z:value(z,G,0,p)
    cubic=list(map(at,P));v=cubic[3];assert v
    for r in (1,k,x):assert sum(c*r**i for i,c in enumerate(cubic))%p==0
    D,E,U,V=map(at,cc)
    assert (D-E)%p==(U-V)%p==0 and all(not at(z) for z in eq)
    print('[M] true regular shape, stage-ten node',G,'recovers the cubic roots',1,k,x,
          'and the physical opening scale 1; linear-test pivots',E,V)
    for i in range(7):
        bad=y.copy();bad[i]=(bad[i]+1)%p
        _,tests,_=equations(bad)
        ups=[polynomial(at_a(pol(str(z).replace('a','b')),0,p),p) for z in tests]
        if reduce(lambda s,t:s.gcd(t),ups).degree()==0:
            print('[M] adding one to moment',i+1,'gives unit univariate prefix gcd');return
    raise ValueError('no contrasting moment control')
if __name__=='__main__':
    control()
