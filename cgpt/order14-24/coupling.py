"""Retain the nonzero central edge in A2. Rank over Q[z]/h."""
import itertools
from double_node import shape, conditions, bilinear, J, run, P, z, one

def rank(rows,h):
    A=[[v.rem(h) for v in row] for row in rows]
    i=0
    for j in range(5):
        k=next((k for k in range(i,len(A)) if A[k][j]),None)
        if k is None:continue
        A[i],A[k]=A[k],A[i]
        a,b,g=A[i][j].gcdex(h)
        assert g==one
        A[i]=[(s*a).rem(h) for s in A[i]]
        for k in range(i+1,len(A)):
            t=A[k][j]
            if t:A[k]=[(u-t*v).rem(h) for u,v in zip(A[k],A[i])]
        i+=1
    return i

def main():
    for iszero in (False,True):
        for m,n in itertools.combinations(range(1,6),2):
            g=run(m,n,iszero)
            f,w=shape(m,n,iszero)
            A=conditions(f,w)
            if not g:
                assert iszero and n==m+1
                print("   consecutive powers at zero force B(Jf,g)=0 by hand")
            elif g!=one:
                for h,_ in g.factor_list()[1]:
                    a,b=rank(A,h),rank(A+[bilinear(J(f))],h)
                    print("   factor",h,"ranks",a,b,"excluded by coupling" if a==b else "survives coupling",flush=True)
if __name__=='__main__':main()
