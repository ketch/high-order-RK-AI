"""Verify the exclusions above all factors of Res_D(C,C_D)."""
from pathlib import Path
import sys
sys.setrecursionlimit(10000)
import numpy as np
import sympy as sp
from exceptional_elim import setup, grid_norm, a,b,pol,at_a,value,polynomial,test_scale
from algebra import factor_a
from algebraic import Fibre

def polynomial_a(h):
    return pol(' + '.join(str(v)+'*a^'+str(j) for j,v in enumerate(h) if v).replace('+ -','- '))

def places(h):
    for pv in sp.primerange(1009,5000):
        p=int(pv)
        if not h[-1]%p:continue
        x=np.arange(p);y=0
        for v in h[::-1]:y=(y*x+v%p)%p
        for r in np.nonzero(y==0)[0]:
            r=int(r)
            if sum(j*(v%p)*pow(r,j-1,p) for j,v in enumerate(h) if j)%p:yield p,r

def records(file):
    for line in open(file):
        mu,sz,*h=map(int,line.split())
        assert sz==len(h) and h[-1] and mu>0
        yield mu,h

def coeff(C,j):
    return pol(' + '.join(v.split('*b')[0] for v in str(C).replace(' - ',' + -').split(' + ') if v.endswith('*b^'+str(j))).replace('+ -','- '))

def verify(state,w):
    _,pars,n,P,Q,extra=setup(state)
    t,s,beta,u=pars
    R=grid_norm(P,Q)
    C,=[v for v in R.factors() if v.deg()==(90,54)]
    # The resultant computation below must use this very C.
    from export import emit
    import io,contextlib
    printed=io.StringIO()
    with contextlib.redirect_stdout(printed):emit(C)
    with (w/state).open() as f:
        assert f.read(len(printed.getvalue()))==printed.getvalue()
    opening=a*(a-1)*((2*a*a-6*a+5)*(2*a-5) if state=='Ib' else (6*a*a-15*a+10)*(a-2))
    assert (R/C).rem(C) and all(not (opening*b*t*u).rem(v) for v in (R/C).factors())
    assert all(not (opening*b*t*u).rem(v) for z in extra for v in z.factors())
    assert all(not opening.rem(v) for v in extra[1].factors())
    print(state,'moving factor simple off guards and verticals',flush=True)
    factors=list(records(w/(state+'.split')))
    assert len(factors)==17 and sum((len(h)-1)*mu for mu,h in factors)==9305
    for mu,h in factors:
        d=len(h)-1
        if d<=70:
            L=polynomial_a(h)
            assert [(v.deg()[0],e) for v,e in factor_a(L)]==[(d,1)]
            if not opening.rem(L):
                print(state,'degree',d,'x',mu,'excluded opening or restored vertical',L,flush=True);continue
        if d==70:
            assert not coeff(C,54).rem(L)
            for p,r in places(h):
                g=polynomial(at_a(C,r,p),p)
                if g.degree()==53 and g.gcd(g.diff()).degree()==0:break
            else:raise AssertionError('infinity')
            print(state,'degree 70, leading coefficient zero, squarefree degree 53 at',p,r,flush=True)
            continue
        if d>70:
            for p,r in places(h):
                g=polynomial(at_a(C,r,p),p)
                if g.degree()!=54:continue
                node=g.gcd(g.diff())
                if node.degree()!=1:continue
                D=-int(node.monic().nth(0))%p
                result=test_scale(p,r,D,n,P,Q,pars)
                if result and result[0].startswith('trace nonzero') and result[-1]==mu:
                    cs=polynomial([value(v,r,D,p) for v in P],p).gcd(polynomial([value(v,r,D,p) for v in Q],p))
                    if cs.gcd(cs.diff()).degree()==0:break
            else:raise AssertionError('large orbit')
            print(state,'degree',d,'x',mu,'place p,a,D',p,r,D,'residual scales',cs.monic().as_expr(),'all traces units',flush=True)
            continue
        # Construct all repeated roots over K=Q[a]/L by known small equations.
        F=Fibre(L)
        order=0
        if (d,mu) in [(1,162),(2,90)]:root=F.b;m=12 if d==1 else 6;label='D=0'
        elif (d,mu) in [(4,306),(5,60),(4,24),(4,6)]:
            root=F.gcd([C,t]);m={306:18,60:6,24:5,6:2}[mu];label='t=0'
            if root.degree()>1:root=root.exquo(root.gcd(root.diff(F.b)))
        else:
            assert (d,mu) in [(1,26),(2,24),(12,3)]
            m=2 if d==12 else 3
            root=F.gcd(P[:m]+Q[:m]);order=m
            root=root.exquo(root.gcd(root.diff(F.b)));label='only zero scale'
        print(state,'degree',d,'x',mu,'candidate node degree',root.degree(),'power',m,label,flush=True)
        assert root.degree()>0 and not F.get(C).rem(root**m)
        if order:
            assert all(not F.get(v).rem(root) for v in P[:order]+Q[:order])
        for p,r in places(h):
            g=polynomial(at_a(C,r,p),p)
            if g.degree()!=54:continue
            common=g.gcd(g.diff())
            if common.degree()!=root.degree()*(m-1):continue
            if order:
                rs=common.exquo(common.gcd(common.diff()))
                if rs.degree()!=root.degree() or len(rs.ground_roots())!=root.degree():continue
                def excludes(D):
                    rows=[polynomial([value(v,r,D,p) for v in row[order:]],p) for row in (P,Q)]
                    return rows[0].degree()==6-order and rows[0].gcd(rows[1]).degree()==0
                if not all(excludes(int(D)%p) for D in rs.ground_roots()):continue
            print(' verified at',p,r,'critical gcd degree',common.degree(),flush=True)
            break
        else:raise AssertionError('small orbit')
    print('all critical fibres excluded',state,flush=True)

if __name__=='__main__':verify(sys.argv[1],Path(sys.argv[2]))
