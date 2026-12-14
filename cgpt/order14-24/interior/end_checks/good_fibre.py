"""Remove exact opening, rank and scale boundaries before a good-place test."""
from rational import *
from algebra import fibre_gcd
from functools import reduce
def strip(L,C,H):
    # C is monic after the first gcd; work up to arbitrary nonzero scalars.
    F=Fibre(L)
    while C.deg()[1]>0:
        d=fibre_gcd(L,C,H)
        if d.deg()[1]<=0:break
        if d.deg()[1]==C.deg()[1]:return pol(1)
        C=F.unpack(F.get(C).exquo(F.get(d)))
    return C
def intersect(L,P,Q):
    return fibre_gcd(L,P,Q)

def strata(L,C,f):
    M=cof(qcols(f))
    for h in (f[0],f[-1]):C=strip(L,C,h)
    pieces=[]
    for lo in range(7):
        if C.deg()[1]<=0:break
        yes=intersect(L,C,M[lo]);no=strip(L,C,yes)
        if no.deg()[1]>0:
            for hi in reversed(range(lo,7)):
                if no.deg()[1]<=0:break
                zero=intersect(L,no,M[hi]);good=strip(L,no,zero)
                if good.deg()[1]>0:pieces.append((good,lo,hi))
                no=zero
        C=yes
    return pieces,M

def scale_fibre(st,branch,L,C,D,f):
    pieces,M=strata(L,C,f)
    for G,lo,hi in pieces:
        if not D:D=pol(0)
        ok=False
        for p0 in S.primerange(1009,6000):
            p=int(p0)
            for av in linear_places(L,p):
                co=polynomial(at_a(G,av,p),p)
                if co.degree()!=G.deg()[1]:continue
                roots=co.gcd(polynomial(at_a(D,av,p),p))
                if roots.degree()==0:
                    ok=True;break
                # Nonlinear residue factors can often be removed by the scale
                # discriminant without constructing their extension fields.
                fs=roots.factor_list()[1]
                if any(h.degree()>1 for h,e in fs):continue
                for h,e in fs:
                    bv=-int(h.nth(0))*pow(int(h.nth(1)),-1,p)%p
                    v=[value(z,av,bv,p) for z in f]
                    coeff=[value(z,av,bv,p)*k%p for z,k in zip(M,K)]
                    if not (v[0] and v[-1] and coeff[lo] and coeff[hi]):break
                    out=check_place(branch,p,v,coeff[lo:hi+1],[])
                    if out is None:break
                else:ok=True;break
            if ok:break
        assert ok,('no good fibre place',st,branch,str(L),G.deg())
        print('[X] degree',L.deg()[0],'b stratum',G.deg()[1],'scale range',lo,hi,'place',p,av,'residue gcd degree',roots.degree(),flush=True)
