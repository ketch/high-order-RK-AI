"""Exact local divisor charges at nonmonomial central boundary pairs."""
from contextlib import redirect_stdout
from fractions import Fraction
from io import StringIO
from itertools import combinations
import sympy as sp
from sympy.polys.agca.extensions import MonogenicFiniteExtension
from a2_sections import base
from a2_round3 import moment_matrix, weights
from a2_quartic_sections import gram
from central_matrix import global_forms
import double_node as dn


def kernel(rows, field):
    A=[list(row) for row in rows]
    n=len(A[0]);piv=[]
    for j in range(n):
        i=len(piv)
        hit=next((r for r in range(i,len(A)) if A[r][j]),None)
        if hit is None:continue
        A[i],A[hit]=A[hit],A[i]
        inv=field.one/A[i][j]
        A[i]=[x*inv for x in A[i]]
        for r in range(len(A)):
            if r==i:continue
            c=A[r][j]
            if c:A[r]=[x-c*y for x,y in zip(A[r],A[i])]
        piv.append(j)
    return [[field.one if i==j else -A[piv.index(i)][j] if i in piv else field.zero
             for i in range(n)] for j in range(n) if j not in piv]


def boundary():
    w=sp.Symbol('w')
    seen={}
    for m,n in combinations(range(1,6),2):
        if (m,n)==(1,5):continue   # only precharge violations of an outer guard
        with redirect_stdout(StringIO()):factors=dn.run(m,n,False).factor_list()[1]
        coeff,_=dn.shape(m,n,False)
        for h,_ in factors:
            poly=sp.Poly(h.as_expr().subs(dn.z.as_expr(),w),w,domain=sp.QQ)
            for reflected in (False,True):
                origin=1-w if reflected else w
                L=sp.Poly(poly.as_expr().subs(w,origin),w,domain=sp.QQ).monic()
                if not L.eval(0) or not L.eval(1):continue
                field=MonogenicFiniteExtension(L)
                to=field.convert
                f=[to(v.as_expr().subs(dn.z.as_expr(),origin)) for v in coeff[1:]]
                eq=global_forms(origin)
                rows=[[sum(to(v)*u for v,u in zip(row,f)) for row in form] for form in eq]
                g,=kernel(rows,field)
                if reflected:f,g=g,f
                # Both nonmonomial rules out the ten constant central sections.
                assert min(sum(bool(v) for v in z) for z in (f,g))>=2
                assert not f[0]*f[-1]*g[0]*g[-1]
                S=[sum(g[j-1]*to(gram(i,j+1)-(1-w)*gram(i,j)) for j in range(1,6))
                   for i in range(1,8)]
                ell=weights(S)
                assert not sum(x*y for x,y in zip(ell,f))
                corank=len(kernel(moment_matrix(f,ell),field))
                if not corank:continue
                def key(z):
                    unit=next(v for v in z if v)
                    return tuple(str(v/unit) for v in z)
                k=(str(L.as_expr()),key(f),key(g))
                from a2_quartic_contact import contact
                order,reason=contact(f,g,to(w),field,corank)
                if k in seen:
                    assert seen[k]==order*L.degree()
                    continue
                seen[k]=order*L.degree()
                print('[X] boundary (valuation,degree)',(m,n),'reflected',reflected,
                      'orbit degree',L.degree(),'Gram corank',corank,reason,order,flush=True)
    print('[X] distinct certified boundary charges',sum(seen.values()),flush=True)
    assert sum(seen.values())==90
    return sum(seen.values())


if __name__=='__main__':boundary()
