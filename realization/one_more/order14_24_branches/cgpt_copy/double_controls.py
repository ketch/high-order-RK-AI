"""Check the positive controls by deleting the first bilinear equation."""
import itertools
from double_node import forms
from drop import red

def null(M,p):
    R=[v[:] for v in M]
    piv={}
    for j in range(5):
        pos=len(piv)
        t=next((i for i in range(pos,len(R)) if R[i][j]%p),None)
        if t is None:continue
        R[pos],R[t]=R[t],R[pos]
        R[pos]=[q*pow(R[pos][j]%p,-1,p)%p for q in R[pos]]
        for k,r in enumerate(R):
            if k!=pos:R[k]=[(a-r[j]*b)%p for a,b in zip(r,R[pos])]
        piv[j]=pos
    if len(piv)==5:return None
    f=next(i for i in range(5) if i not in piv)
    v=[0]*5;v[f]=1
    for j,k in piv.items():v[j]=-R[k][f]%p
    assert all(sum(a*b for a,b in zip(r,v))%p==0 for r in M)
    return v

def check(m,n,iszero):
    rows=forms(m,n,iszero)
    p=17
    for a in (1,2):
        M=[[sum(red(c,p)*pow(a,e[0],p) for e,c in q.items())%p for q in r] for r in rows]
        v=null(M,p)
        if iszero and n==m+1:
            assert v is not None
            print("   all rows already hold: p,z,partner =",p,a,v)
            return
        if v is None:
            v=null(M[1:],p)
            if v is not None:
                assert sum(b*c for b,c in zip(M[0],v))%p
                print("   omit bilinear row 1 p,z,partner =",p,a,v)
                return
    raise AssertionError("deletion witness missing")
if __name__=='__main__':
    for zero_node in (False,True):
        for m,n in itertools.combinations(range(1,6),2):
            print("w=0" if zero_node else "w!=0",m,n,flush=True)
            check(m,n,zero_node)
