"""Backward propagation in the normalized double node for I-beta and II-alpha."""
from ia_curve import curves, inverse_pairing
from shape import *
from algebra import cof,grid_norm
from fractions import Fraction
from functools import cache

def high(st):
    if st=='IIa':
        A=a**3*(6*a*a-15*a+10)
        return [j*(a**(j-1)-A) for j in range(2,7)]
    P=[pol(1)];W=[pol(0)]
    for j in range(2,6):P.append(a*P[-1]);W.append(a*W[-1]+j)
    op=lambda v:2*v[4]-6*v[3]+5*v[2]
    return prim([p*op(W)-w*op(P) for p,w in zip(P,W)])[0]

def matrix(n,D):
    R=[]
    for j in range(4,7):
        L=j*((j-1)*D*n[j-2]-(j+1)*n[j-1]);M=j*D*n[j-1]-(j+1)*n[j]
        R.append([L,M,-n[j],(j+1)*(n[j]-M)])
    return R

def moments(D,t,s,beta,u,hi):
    # t,s,beta are numerators with common denominator u. Use one projective
    # normalization for all the moments, including n0.
    nn=[pol(0),pol(0)]+hi
    for j in (3,2):
        lo=j*((j+1)*(D*u+t)-D*s)*nn[j-1]+(beta-(j+1)*((j+2)*u-s))*nn[j]
        nn=[v*(j*(j-1)*D*t) for v in nn];nn[j-2]=lo
    return prim(nn)

def scales(D,t,s,beta,u,n):
    I=inverse_pairing()
    const=lambda z:Fraction(int(z.p),int(z.q))
    fc=[[const(I[i,j])*n[j+1] for j in range(6)] for i in range(6)]
    f1=[pol(0)]+fc[0]
    jf=[pol(0)]+[sum((fc[i][j]*Fraction(1,i+2) for i in range(6)),pol(0)) for j in range(6)]
    p0=[-n[0]]+[sum((fc[i][j]*Fraction(1,(i+2)*(i+3)) for i in range(6)),pol(0)) for j in range(6)]
    second=[(D*(s-2*u)-2*t)*n[0]-(2*(s-3*u)+beta)*n[1]]
    for j in range(1,8):
        second.append(D*(t*jf[j-1]+((u*f1[j] if j<7 else 0)-t*f1[j-1])*Fraction(1,56)))
    P,p=prim(p0);Q,q=prim(second)
    return P,Q,[p,q]

def setup(st):
    hi=high(st);M=matrix([0,0]+hi,b)
    (t,s,beta,u),content=prim(cof(M))
    n,ct=moments(b,t,s,beta,u,hi)
    P,Q,common=scales(b,t,s,beta,u,n)
    return M,(t,s,beta,u),n,P,Q,[ct,content,*common]

def moving(st):
    M,(t,s,be,u),n,P,Q,extra=setup(st)
    guard=b*t*u*(a*(a-1) if st=='IIa' else pol(1))
    for v in extra:guard*=v
    H=grid_norm(P,Q);assert H
    fac=[v for v in H.factors() if guard.rem(v)]
    return fac

if __name__=='__main__':
    st=sys.argv[1];fs=moving(st)
    print('[X]',st,'moving scale-resultant factors',[(p.deg(),str(p)[:125]) for p in fs],flush=True)
