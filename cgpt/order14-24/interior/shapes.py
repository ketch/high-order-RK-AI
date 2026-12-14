"""Normalized state charts and polynomial prefix tests for the interior A branches."""
import itertools
from fractions import Fraction
from algebra import pol,prim,cof,det,pad,jj,tt,combine,dot,qcols

a,b=pol('a'),pol('b')
def mulnode(v,x):
    return [p-x*r for p,r in zip(tt(v),pad(v,len(v)+1))]
def stage(state,exception=None,identity_mod=None):
    one=pol(1)
    II=state.startswith('II')
    alpha=state.endswith('a')
    # For I use a=x in beta and b=d. In alpha use a=d, b=n1.
    # For II use a=k, b=x or b=n1.
    k=a if II else None
    x=b if II else a
    d=(a if alpha else b) if not II else None
    if exception:
        k,x,d=exception[0](k,x,d)
    q=mulnode(mulnode(mulnode([one],one),Fraction(1,2)),k) if II else [pol(0),one,-2*one,one]
    F=([k**j-k**3*(6*k*k-15*k+10) for j in range(1,6)] if II
       else [one+d]+[pol(j) for j in range(2,6)])
    if alpha:
        N=[b]+[(j+1)*v for j,v in enumerate(F,1)]
        rows=[F,[j*v for j,v in enumerate(F,1)],N[:5]]
        h=jj(q)
        excs=None
    else:
        A=[one];P=[pol(0)]
        for v in F:
            A.append(x*A[-1]); P.append(x*P[-1]+v)
        ell=jj(jj(q))
        e=dot(ell,A);p=dot(ell,P)
        if exception:
            N=combine(A,P,one,b) if exception[1] else combine(A,P,b,one)
        else:
            N=combine(A,P,p,-e)
        excs=[e,p]
        # A zero raw N is an exceptional chart, never silently canceled.
        rows=[F,N[:5],[N[j]*Fraction(1,j+1) for j in range(1,6)]]
        h=mulnode(q,x)
    if identity_mod is not None:
        for row in rows:
            value=dot(row,h)
            assert not (value.rem(identity_mod) if identity_mod else value)
    r=cof([v[:4] for v in rows])
    r,rc=prim(r)
    if identity_mod is not None:
        for row in rows:
            value=dot(row,r)
            assert not (value.rem(identity_mod) if identity_mod else value)
    return h,pad(r,5),rc,N,excs

def linear_equations(h,q,flag):
    if flag=='F4':
        base=[h,q]
        der=lambda v:[i*a for i,a in enumerate(v,1)]
        hcol,qcol=der(h),der(q)
    else:
        base=[pad(v,6) for v in (h,q,tt(h),tt(q))]
        hcol,qcol=jj(h),jj(q)
    ans=[]
    for ix in itertools.combinations(range(len(hcol)),len(base)+1):
        rows=[[v[i] for i in ix] for v in base]
        minor=cof(rows)
        ans.append((dot(minor,[hcol[i] for i in ix]),dot(minor,[qcol[i] for i in ix])))
    return ans

def tail_test(f,q):
    return det(qcols(f)+[pad(jj(jj(q)),7)])

def in_state(state):
    if state.endswith('a'):return [a*(a-1)] if state.startswith('II') else [a]
    return [a*(a-1)] if state.startswith('II') else [b]

def regular(state,flag,exception=None):
    h,q,rc,N,extra=stage(state,exception)
    pairs=linear_equations(h,q,flag)
    if not any(v for _,v in pairs):
        return h,q,rc,pairs,None
    # Pick a small chart. Its complement will be processed separately.
    m,n=min(((u,v) for u,v in pairs if v),key=lambda p:sum(p[1].deg()))
    f,content=prim(combine(h,q,n,-m))
    constraints=[u*n-v*m for u,v in pairs]
    constraints+=[tail_test(f,q)]
    return h,q,rc,pairs,(m,n,f,constraints)
