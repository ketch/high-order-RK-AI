"""Arithmetic circuit for the two univariate A2 prefix rank tests over Q.

Products may be ordinary commutative ring products or products of commuting
matrices. The caller supplies the unit. Prefix coefficients are evaluated by
interpolation only at distinct rational integers. No pivot in those coefficients
is required, including at multiple roots or after a degree drop.
"""
from fractions import Fraction


def det(A,one):
    """Berkowitz recursion using the last principal block; no pivot divisions."""
    coeff=[one]
    for i in reversed(range(len(A))):
        col=[A[j][i] for j in range(i+1,len(A))]
        row=A[i][i+1:]
        conv=[one,-A[i][i]]
        for j in range(len(col)):
            conv.append(-sum((x*y for x,y in zip(row,col)),0*one))
            if j+1<len(col):
                col=[sum((x*y for x,y in zip(r[i+1:],col)),0*one) for r in A[i+1:]]
        coeff=[sum((conv[t-h]*coeff[h] for h in range(min(t,len(coeff)-1)+1)),0*one)
               for t in range(len(coeff)+1)]
    return (-1)**len(A)*coeff[-1]


def interpolate(values,one):
    result=[0*one]*len(values)
    base=[Fraction(1)]
    for j in range(len(values)):
        for i,z in enumerate(base):result[i]=result[i]+values[0]*z
        values=[b-a for a,b in zip(values,values[1:])]
        base=[(p-j*q)/(j+1) for p,q in zip([Fraction(0)]+base,base+[Fraction(0)])]
    return result


def prefix(S,one):
    first=[];second=[]
    for x in range(13):
        H=[y-x*z for z,y in zip(S,S[1:])]
        P=[]
        for col in range(4):
            rows=[r[:col]+r[col+1:] for r in (H[i:i+4] for i in range(3))]
            P.append((-1)**col*det(rows,one))
        def moment(r,l,j):
            from math import factorial
            return sum((z*r[i+l+j-1]*Fraction(factorial(i+l),factorial(i+l+j))
                        for i,z in enumerate(P)),0*one)
        D,E=2*moment(S,2,2),moment(S,1,2)
        U,V=2*moment(H,2,1),moment(H,1,1)
        if x<8:first.append(D*V-E*U)
        second.append(sum((v*D**i*E**(3-i) for i,v in enumerate(P)),0*one))
    A,B=interpolate(first,one),interpolate(second,one)
    sy=[]
    for f,k in [(A,12),(B,7)]:
        for j in range(k):sy.append([0*one]*j+f[::-1]+[0*one]*(k-1-j))
    return det(sy,one)


def rank_test_blocks(w,Z,one,left,right):
    """Return the two horizontal block rows; compare ranks after scalar expansion."""
    from a2_round3 import weights,moment_matrix
    from math import factorial
    def test(f,g,w,kind):
        # S_i=B(t^i,(t'-(1-w))g). Keep the same coefficient indexing as the tensor.
        sextic=[v-(1-w)*u for v,u in zip([0*one]+g,g+[0*one])]
        S=[sum((v*Fraction(factorial(i)*factorial(j),factorial(i+j+1))
                for j,v in enumerate(sextic,1)),0*one) for i in range(1,8)]
        return det(moment_matrix(f,weights(S)),one) if kind=='quartic' else prefix(S,one)
    f=[Z[i,0] for i in range(5)]
    g=[Z[0,j] for j in range(5)]
    cuts=[test(f,g,w,left),test(g,f,1-w,right)]
    return cuts,cuts+[(Z[0,0]*Z[4,4])**70]


def univariate_system(w,chart,left,right):
    """Exact Q(w) circuit. The chart guard is det(D); w=0,1 are excluded.

    For a specialized w call this only on an invertible chart. The adjugate
    gives a shared factor det(D), a unit at every node in this chart.
    """
    import sympy as sp
    from sympy.polys.matrices import DomainMatrix
    from a2_round3 import pencil
    from central_matrix import projection_rows
    assert chart in (0,1) and {left,right} <= {'regular','quartic'}
    top,low=pencil(w)
    A={ij:sp.Matrix(M) for ij,M in low.items()}
    h=projection_rows()[chart]
    D=sp.Matrix(top).col_join(sum((h[j][i]*M for (i,j),M in A.items()),sp.zeros(70,126)))
    mat=DomainMatrix.from_Matrix(D)
    rhs=DomainMatrix.from_Matrix(sp.zeros(56,70).col_join(sp.eye(70)))
    mat,rhs=mat.unify(rhs)
    lift,_=mat.solve_den_charpoly(rhs)  # adj(D) times the last 70 identity columns
    lift=lift.to_Matrix()
    Z={ij:M*lift for ij,M in A.items()}
    cuts,aug=rank_test_blocks(w,Z,sp.eye(70),left,right)
    return D,sp.Matrix.hstack(*cuts),sp.Matrix.hstack(*aug)


def scalar_control():
    # A scalar at the actual simple place checks the assembled circuit, including
    # its two orientations. Arithmetic in a finite field keeps the calculation small.
    from a2_sections import matrices,shape,residue
    from fractions import Fraction
    class Field(int):
        def __new__(cls,n):return int.__new__(cls,int(n)%1013)
        def __add__(self,b):return Field(int(self)+int(b))
        __radd__=__add__
        def __neg__(self):return Field(-int(self))
        def __sub__(self,b):return Field(int(self)-int(b))
        def __rsub__(self,b):return Field(int(b)-int(self))
        def __mul__(self,b):
            b=Fraction(b)
            return Field(int(self)*b.numerator*pow(b.denominator,-1,1013))
        __rmul__=__mul__
        def __pow__(self,e):return Field(pow(int(self),e,1013))
    f,g=[shape(m,residue(A,B,688,1013),1013) for m,A,B in
         [matrices(Fraction(2,3),t) for t in (False,True)]]
    z={(i,j):Field(u*v) for i,u in enumerate(f) for j,v in enumerate(g)}
    for l,r in [('regular','regular'),('quartic','regular'),('quartic','quartic')]:
        cut,aug=rank_test_blocks(Field(676),z,Field(1),l,r)
        # The two shape vectors carried by Z have the extra factors g1 and f1.
        expectedL=165 if l=='regular' else 292
        expectedR=675 if r=='regular' else 744
        assert list(map(int,aug))==[expectedL,expectedR,329]
        print('[M] assembled guarded rank circuit at the residual simple place',l,r,list(map(int,aug)))


if __name__=='__main__':scalar_control()
