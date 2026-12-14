"""Persistent boundary multiplicities of the projective A2 eliminant."""
from central_matrix import forms,projection_rows
from fractions import Fraction
from math import factorial
from itertools import combinations
import sympy as S
from sympy.polys.matrices import DomainMatrix

def dot(r,f,g):
    return sum(g[j]*sum(x*y for x,y in zip(row,f)) for j,row in enumerate(r))
def verify():
    w=S.Symbol('w');F=S.QQ.frac_field(w)
    cast=F.from_sympy
    def matrix_form(row):
        return [[cast(S.sympify(v)) for v in j] for j in row]
    eqs=[matrix_form(v) for v in forms(w,normalize=False)]
    l,n=[matrix_form(v) for v in projection_rows()]
    f0s=[[1,-14,56,-84,42],[1,-16,72,-120,66],[1,-18,90,-165,99],
         [1,-20,110,-220,143],[1,-22,132,-286,1001]]
    f0s[-1][-1]=Fraction(1001,5)
    seen=set()
    assert all(dot(row,[1,11,10,11,1],[12,7,2,15,5]) % 17 == 0 for row in forms(Fraction(3)))
    print("[M] planted A2 pair satisfies all eight projective forms at the given node")
    for j,coeff in enumerate(f0s):
        for swap in (False,True):
            f0=[F.convert(v) for v in coeff]
            g0=[F.convert(i==j) for i in range(5)]
            fixf,fixg=0,j
            if swap:f0,g0,fixf,fixg=g0,f0,j,0
            den=dot(n,f0,g0);assert den
            t0=-dot(l,f0,g0)/den
            assert t0 not in seen;seen.add(t0)
            row=[[z+t0*y for z,y in zip(u,v)] for u,v in zip(l,n)]
            rows=[*eqs,row]
            assert all(not dot(m,f0,g0) for m in rows)
            if j==0:
                print('[X] persistent boundary',j+1,'swap',int(swap),'projection',t0,'multiplicity at least',1,flush=True)
                continue
            vi=[i for i in range(5) if i!=fixf];vj=[i for i in range(5) if i!=fixg]
            jac=[[sum(g0[k]*m[k][i] for k in range(5)) for i in vi]+
                 [sum(f0[k]*m[i][k] for k in range(5)) for i in vj] for m in rows]
            JM=DomainMatrix(jac,(9,8),F)
            _,piv=JM.transpose().rref();assert len(piv)==8
            inv=JM.extract(piv,range(8)).inv()
            f,g=[f0],[g0]
            for d in range(1,j+1):
                rhs=[-sum(dot(m,f[h],g[d-h]) for h in range(1,d)) for m in rows]
                rhs[-1]-=sum(dot(n,f[h],g[d-1-h]) for h in range(d))
                rhs=DomainMatrix([[F.convert(x)] for x in rhs],(9,1),F)
                sol=inv*rhs.extract(piv,[0])
                assert JM*sol==rhs
                vec=[v[0] for v in sol.to_list()];ff=[F.zero]*5;gg=ff.copy()
                for i,v in zip(vi,vec):ff[i]=v
                for i,v in zip(vj,vec[4:]):gg[i]=v
                f.append(ff);g.append(gg)
            print('[X] persistent boundary',j+1,'swap',int(swap),'projection',t0,'multiplicity at least',j+1,flush=True)
if __name__=='__main__':verify()
