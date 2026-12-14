"""Exact shape orbits over Q[a]/L, with one simple place per irreducible factor."""
from slices import *
from algebra import qcols,cof,value,at_a,horner
from shapes import a,b
from fiber import scale_test
import sympy as S
from records import record

def subst_b(polynomial,v,L):
    expr=S.Poly(str(polynomial).replace('^','**'),S.Symbol('b'))
    out=pol(0)
    for c in expr.all_coeffs():
        out=(out*v+pol(str(c).replace('**','^'))).rem(L)
    return out

def shape_orbits(state,flag,L,exc):
    F=Fibre(L)
    for typ,l,g,h,q in decompose(state,flag,L,exc):
        assert typ in ('regular','pencil'), (typ,str(L))
        if typ=='pencil' and flag=='F4':continue  # the invariant Euler plane has deficient rank
        for fac,e in F.get(g).factor_list()[1]:
            if typ=='regular':
                yield F,fac,h
                continue
            assert fac.degree()==1,(state,flag,'nonlinear pencil base')
            root=b-F.unpack(fac.monic())
            hh=[subst_b(x,root,L) for x in h];qq=[subst_b(x,root,L) for x in q]
            shape=combine(hh,qq,1,b)
            D=F.get(tail_test(shape,qq))
            assert D,('free pencil after tail',state,str(L))
            for z,_ in F.strip(D,[shape[0],shape[4]]).factor_list()[1]:
                yield F,z,shape

def places(F,fac,start=1009,stop=4001):
    U=F.unpack(fac.monic())
    for p0 in S.primerange(start,stop):
        p=int(p0)
        try:
            L=F.mod
            residues=S.Poly.from_list([int(v.p)*pow(int(v.q),-1,p)%p for v in L.all_coeffs()],S.Symbol('x'),modulus=p)
            for h,m in residues.factor_list()[1]:
                if m!=1 or h.degree()!=1:continue
                A=-int(h.nth(0))*pow(int(h.nth(1)),-1,p)%p
                co=at_a(U,A,p)
                if len(co)-1!=fac.degree() or not co[-1]:continue
                z=S.Poly.from_list(co[::-1],S.Symbol('x'),modulus=p)
                for h,m in z.factor_list()[1]:
                    if m==1 and h.degree()==1:
                        yield p,A,-int(h.nth(0))*pow(int(h.nth(1)),-1,p)%p
        except (ZeroDivisionError,ArithmeticError):continue

def check_shape(F,fac,shape):
    # Reduce modulo the irreducible shape orbit before computing determinants.
    f=[F.unpack(F.get(v)%fac) for v in shape]
    if not f[0] or not f[-1]:return 'zero outer coefficient'
    normal=cof(qcols(f))
    if all(not(F.get(v)%fac) for v in normal):return 'rank below six'
    for p,A,B in places(F,fac):
        v=[value(x,A,B,p) for x in f]
        if scale_test(v,p,report=True)==(True,True):
            return 'both scale gcds are units at '+str((p,A,B))
        if p>1090:break
    return 'survives quick scale test'

def run():
    for i,(L,e) in enumerate(charts(),4):
        for flag in ('F4','F2'):
            results=[]
            for F,g,shape in shape_orbits('IIb',flag,L,e):
                record('exceptional','b_or_pencil',chart=i,flag=flag,base=str(F.L),factor=str(F.unpack(g)),shape=[str(z) for z in shape])
                why=check_shape(F,g,shape)
                assert 'survives' not in why,why
                results.append((g.degree(),why))
            print('[X] chart',i,flag,results,flush=True)

if __name__=='__main__':run()
