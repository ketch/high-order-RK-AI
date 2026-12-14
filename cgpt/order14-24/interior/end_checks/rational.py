"""Factor the scale projections for a rational one-parameter family, then test partners."""
from slices import *
from algebra import qcols,cof,prim,det,value,at_a,linear_places
from fiber import K,cols,compact,rank
from shapes import a,b
from partner import opposite
from math import factorial
from fractions import Fraction
import sympy as S
import os
from records import record

def package(f):
    rows=qcols(f); raw=cof(rows); M,content=prim(raw)
    F=sum((K[j]*v*b**j for j,v in enumerate(M)),pol(0))
    derivative=sum((j*K[j]*v*b**(j-1) for j,v in enumerate(M) if j),pol(0))
    omitted=max(j for j in range(7) if M[j])
    pi=[j for j in range(7) if j!=omitted]
    kc=[K[j]*b**j for j in pi]
    square=[[r[j] for j in pi] for r in rows]
    E=[det(square[:i]+[kc]+square[i+1:]) for i in range(5)]
    E,_=prim(E)
    H=E[0]*E[4]**2-E[1]*E[3]*E[4]+E[2]*E[3]**2
    # Multiplying by an extra factor at the pivot boundary is necessary if
    # cancellations were made there. Handle the entire pivot boundary separately.
    left=next(j for j in range(7) if j not in pi)
    return F,derivative,H,M[left],content,M

def polynomial(f,p):
    return S.Poly.from_list(f[::-1],S.Symbol('t'),modulus=p)

def B(v,g,p):
    return sum(x*y*factorial(i)*factorial(j)*pow(factorial(i+j+1),-1,p)
               for i,x in enumerate(v,1) for j,y in enumerate(g,1))%p

def A2full(f,g,w,p):
    J=lambda v:[0]+[x*pow(i+2,-1,p)%p for i,x in enumerate(v)]
    T=lambda v:[0]+v
    L=lambda v:[(x-w*y)%p for x,y in zip(T(v),v+[0])]
    return all(not B(v,g,p) for v in (L(f),L(T(f)),L(J(f)),L(T(T(f))),L(T(J(f))),J(J(f)),T(J(J(f))),J(J(J(f)))))

def check_place(branch,p,v,scale_poly,candidates):
    from prefix import diagnostics
    phi=polynomial(scale_poly,p)
    rows=cols(v,p); ck=compact(rows,p)
    if ck is None:return None
    m,pi=ck
    if branch==2:
        G=phi.gcd(phi.diff())
    else:
        A=[[rows[j][i] for j in range(6)]+[int(i==l)*K[l] for l in range(7)] for i in pi]
        pi2,R=rank(A,p)
        E=[polynomial(r[6:],p) for r in R]
        H=E[0]*E[4]**2-E[1]*E[3]*E[4]+E[2]*E[3]**2
        G=phi.gcd(H)
    if G.degree()==0:return []
    factors=G.factor_list()[1]
    if any(t.degree()!=1 for t,e in factors):return None
    for t,e in factors:
        c=-int(t.nth(0))*pow(int(t.nth(1)),-1,p)%p
        if not c:return None
        f=[x*pow(c,4-j,p)%p for j,x in enumerate(v)]
        if branch==2:nodes=[None]
        else:
            U,V,X,Y,Z=[int(z.eval(c))%p for z in E[:5]]
            if Z:
                W=-Y*pow(Z,-1,p)%p
                nodes=[c*W%p] if not (U+V*W+X*W*W)%p else []
            elif X:
                if Y:nodes=[]
                else:
                    roots=polynomial([U,V,X],p).factor_list()[1]
                    if any(t.degree()!=1 for t,e in roots):return None
                    nodes=[(-int(t.nth(0))*pow(int(t.nth(1)),-1,p)*c)%p for t,e in roots]
            else:return None # possible common node at infinity in this specialization
        for w in nodes:
            g=opposite(f,w,p)
            if g is None:
                if branch==2:return None
                candidates.append((c,w,'division residual'));continue
            if not g[0] or not g[-1]:return None
            if branch==3 and not A2full(f,g,w,p):
                candidates.append((c,w,'central moment'));continue
            bad=diagnostics([0]+g,[0]+f,0 if branch==2 else (1-w)%p,p,zero_edge=branch==2,controls=True)
            if bad:return None
            candidates.append((c,w,'eight opposite prefixes'))
    return candidates

def certify_factor(branch,L,f,M):
    Ms=[v.rem(L) for v in M]
    lo=next(j for j,v in enumerate(Ms) if v)
    hi=max(j for j,v in enumerate(Ms) if v)
    for prime in S.primerange(1009,3000):
        p=int(prime)
        for av in linear_places(L,p):
            v=[value(z,av,0,p) for z in f]
            if not v[0] or not v[-1]:continue
            co=[value(z,av,0,p)*K[j]%p for j,z in enumerate(Ms)]
            if not co[lo] or not co[hi]:continue
            out=check_place(branch,p,v,co[lo:hi+1],[])
            if out is not None:return (p,av,out)
    raise RuntimeError(('no good place for scale factor',branch,L.deg()))

def solve_family(f,branches=(2,3)):
    f,_=prim(f)
    F,dF,H,pivot,content,M=package(f)
    for br in branches:
        R=F.op(b'r',dF if br==2 else H)
        assert R
        facs=R.factors()+(pivot.factors() if br==3 else [])
        seen=set()
        for L in facs:
            if str(L) in seen:continue
            seen.add(str(L))
            record(os.environ.get('END_FAMILY','ordinary'),'s',branch=br,shape=[str(z) for z in f],factor=str(L))
            if any(not z.rem(L) for z in (content,pol(f[0]),pol(f[-1]))):continue
            p,av,res=certify_factor(br,L,f,M)
            print('[X] branch',br,'irreducible projection degree',L.deg()[0],'place',p,av,'scale outcomes',res,flush=True)

