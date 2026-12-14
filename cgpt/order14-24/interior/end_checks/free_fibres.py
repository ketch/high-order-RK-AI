"""Classify the three-step fibres on the common-quartic component."""
from free_shapes import *
from algebra import at_a,horner,linear_places,fibre_gcd,project_remainder
from orbits import subst_b
from euler import factors
from pathlib import Path
def points(v,p):
    fs=v.factor_list()[1]
    if any(f.degree()!=1 for f,e in fs):return None
    return [-int(f.nth(0))*pow(int(f.nth(1)),-1,p)%p for f,e in fs]
def shape(k,x,z,p):
    f=[1]
    for root in (1,k,x,z):f=[(b-root*a)%p for a,b in zip(f+[0],[0]+f)]
    return f
def main_orbit(L,C,T,D,R):
    for p_ in S.primerange(1009,4001):
        p=int(p_)
        for k in linear_places(L,p):
            V=polynomial(at_a(C,k,p),p)
            if V.degree()!=C.deg()[1]:continue
            gg=V.gcd(polynomial(at_a(R,k,p),p));xs=points(gg,p)
            if xs is None:continue
            res=[]
            for x in xs:
                t=polynomial([value(u,k,x,p) for u in T],p)
                if t.degree()!=len(T)-1:break
                dz=polynomial([value(u,k,x,p) for u in D],p)
                zs=points(t.gcd(dz),p)
                if zs is None:break
                for z in zs:
                    f=shape(k,x,z,p);rank6=compact(cols(f,p),p)
                    if not f[0] or not rank6:break
                    F=[j*v%p for j,v in zip(K,rank6[0])]
                    if not(F[0] and F[-1]):break
                    out=check_place(2,p,f,F,[])
                    if out is None:break
                    res.append((x,z,out))
                else:continue
                break
            else:
                print('[X] all three fibre coordinates',L.deg()[0],p,k,res,flush=True)
                return True
    return False
