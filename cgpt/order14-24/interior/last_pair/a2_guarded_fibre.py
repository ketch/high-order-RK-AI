"""Test a whole rational central fibre in its guarded forty-dimensional algebra."""
from fractions import Fraction
import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from a2_round3 import pencil,projection_rows,moment_matrix,weights
from a2_rank_circuit import det,prefix
from math import factorial


def run(w,p):
    K=sp.GF(p)
    def red(M):return np.array([[x%p for x in row] for row in M],dtype=np.int64)
    def dm(M):return DomainMatrix.from_list(M.tolist(),K)
    def array(M):return np.array(M.to_Matrix().tolist(),dtype=np.int64)%p
    def mul(x,y):return (x@y)%p
    H,M=pencil(w)
    H=red(H);A={k:red(v) for k,v in M.items()}
    for h in projection_rows():
        D=dm(np.vstack([H,sum(h[j][i]*z for (i,j),z in A.items())%p]))
        if D.det():break
    else:raise ValueError('bad chart prime')
    V=array(D.inv())[:,56:]
    Z={k:mul(v,V) for k,v in A.items()}
    U=mul(Z[0,0],Z[4,4])
    T=np.eye(70,dtype=np.int64)
    for _ in range(70):T=mul(T,U)
    cols=dm(T).rref()[1]
    assert len(cols)==40
    basis=T[:,cols]
    rows=list(dm(basis.T).rref()[1])
    left=array(dm(basis[rows,:]).inv())
    class Element:
        def __init__(self,x):self.x=x
        def __add__(self,y):
            return Element((self.x+y.x)%p)
        def __neg__(self):return Element(-self.x)
        def __sub__(self,y):return self+-y
        def __mul__(self,y):
            if isinstance(y,Element):return Element(mul(self.x,y.x))
            q=Fraction(y);s=q.numerator*pow(q.denominator,-1,p)%p
            return Element(self.x*s%p)
        __rmul__=__mul__
        def __pow__(self,e):
            if not e:return one
            z=self**(e//2)
            z=z*z
            return z*self if e%2 else z
    one=Element(np.eye(40,dtype=np.int64))
    def restrict(M):
        action=mul(M,basis);z=mul(left,action[rows,:])
        assert np.array_equal(mul(basis,z),action)
        return Element(z)
    f=[restrict(Z[i,0]) for i in range(5)]
    g=[restrict(Z[0,j]) for j in range(5)]
    for a,b,x in [(f,g,w),(g,f,1-w)]:
        sextic=[v-(1-x)*u for v,u in zip([0*one]+b,b+[0*one])]
        S=[sum((z*Fraction(factorial(i)*factorial(j),factorial(i+j+1))
                for j,z in enumerate(sextic,1)),0*one) for i in range(1,8)]
        G=det(moment_matrix(a,weights(S)),one)
        R=prefix(S,one)
        ranks=[dm(z.x).rank() for z in (G,R)]
        print('[X] rational middle node',x,'prime',p,'stable rank 40; quartic and regular cut ranks',ranks,flush=True)
        assert ranks==[40,40]


if __name__=='__main__':run(3,1009)
