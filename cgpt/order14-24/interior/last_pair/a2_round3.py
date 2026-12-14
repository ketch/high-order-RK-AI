"""Univariate central matrix pencil and the reduced four-by-four quartic test."""
from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement
import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from a2_sections import base
from central_matrix import global_forms, projection_rows
from central_slice import residue, shape
from central_matrix import matrices
from rational import A2full
from one_variable_prefix import equations, opposite_moments
from flag_cubic import over_prime, quartic_polynomials


def moment_matrix(f, ell):
    """The Gram matrix in the basis 1,x,x^2,f[4]*x^3 modulo F=f/t."""
    lead = f[4]
    zero=0*lead
    next_scaled = -sum((a*b for a,b in zip(f[:4], ell[1:])),zero)
    last_scaled = -lead*sum((a*b for a,b in zip(f[:3],ell[2:])),zero) - f[3]*next_scaled
    edge = [lead*ell[3], lead*ell[4], next_scaled]
    return [ell[i:i+3]+[edge[i]] for i in range(3)] + [edge+[last_scaled]]


def weights(S):
    return [S[i+2]*Fraction(1, (i+2)*(i+3)) for i in range(5)]


def check_identity():
    # Work universally on the central hyperplane, localized at the unit f5.
    # Clear that single denominator by scaling ell first.
    from sympy.polys.rings import ring
    R, *v = ring('a b c d e l m n o', sp.ZZ)
    f, low = v[:5], v[5:]
    ell = [f[-1]*x for x in low]+[-sum(a*b for a,b in zip(f[:4],low))]
    H = moment_matrix(f,ell)
    def determinant(A):
        @cache
        def minor(cols):
            if not cols:return R.one
            row=A[len(A)-len(cols)]
            return sum(((-1)**j*row[c]*minor(cols[:j]+cols[j+1:])
                        for j,c in enumerate(cols)),R.zero)
        return minor(tuple(range(len(A))))
    tail = [sum(ell[j]*f[i+j+1] for j in range(4-i)) for i in range(4)]
    syl = []
    for row,shift_count in [(f,3),(tail,4)]:
        for shift in range(shift_count):
            syl.append([R.zero]*shift+row[::-1]+[R.zero]*(shift_count-shift-1))
    z=determinant(H)
    assert z and determinant(syl)==f[-1]**5*z
    print('[X] universal Sylvester determinant = f5^5 times the four-by-four Gram determinant')


def pencil(w):
    """Integer polynomial circuit. No divisions in w, no chosen kernel coordinates."""
    forms = global_forms(w)
    units = [8**i for i in range(5)]
    monomials = [sum(v) for v in combinations_with_replacement(units,5)]
    @cache
    def minor(rows,cols):
        if not rows:return {0:1}
        out={}
        for k,j in enumerate(cols):
            for m,x in minor(rows[:-1],cols[:k]+cols[k+1:]).items():
                for u,c in zip(units,forms[rows[-1]][j]):
                    out[m+u]=out.get(m+u,0)+(-1)**k*c*x
        return out
    idx=tuple(range(5))
    top=[[v.get(m,0) for m in monomials] for rows in combinations(range(8),5)
         for v in [minor(rows,idx)]]
    # Coordinate operators are indexed by f_i and then g_j.
    low={}
    for i,j in ((i,j) for i in idx for j in idx):
        low[i,j]=[[(-1)**j*v.get(m-units[i],0) for m in monomials]
                 for rows in combinations(range(8),4) for v in [minor(rows,idx[:j]+idx[j+1:])]]
    return top,low


def check_pencil(w,p,f,g):
    top,low=pencil(w)
    reduced=lambda rows: np.array([[x%p for x in row] for row in rows],dtype=np.int64)
    H=reduced(top)
    A={ij:reduced(z) for ij,z in low.items()}
    F=sp.GF(p)
    def dm(v):
        return DomainMatrix.from_list(v.tolist(),F)
    def product(x,y):return (x @ y)%p
    for h in projection_rows():
        D=np.vstack([H,sum(h[j][i]*z for (i,j),z in A.items())%p])
        r=dm(D)
        assert r.shape==(126,126)
        if not r.det():continue
        lift=np.array(r.inv().to_Matrix().tolist(),dtype=np.int64)[:,56:]%p
        matrices={ij:product(z,lift) for ij,z in A.items()}
        v=np.array([int(np.prod(t,dtype=object)%p) for t in combinations_with_replacement(f,5)])
        ev=product(D,v)[56:]
        assert any(ev) and not any(product(H,v))
        hn=sum(h[j][i]*f[i]*g[j] for i in range(5) for j in range(5))%p
        assert hn
        for (i,j),op in matrices.items():
            assert not any((hn*product(op,ev)-f[i]*g[j]*ev)%p)
            for other in matrices.values():
                assert np.array_equal(product(op,other),product(other,op))
            for k in range(5):
                left=product(op,matrices[k,0])
                assert np.array_equal(left,product(matrices[k,0],op))
                assert np.array_equal(left,product(matrices[i,0],matrices[k,j]))
        U=product(matrices[0,0],matrices[4,4])
        V=np.eye(70,dtype=np.int64)
        for _ in range(70):V=product(V,U)
        rank=dm(V).rank()
        print('[X] 25 commuting coordinate operators on a 70-dimensional fibre; guarded image rank',
              rank,'at',p,w)
        assert rank==40
        return
    raise AssertionError('neither denominator survived at the test place')


def deletion_controls():
    from rational import rank,cols,B
    p=19
    examples=[
        (3,[1,6,18,11,5],[1,9,8,3,11],[(0,15),(1,4)]),
        (11,[1,13,1,11,1],[4,11,12,4,7],[(2,0),(0,12)]),
    ]
    for w,f,g,expected in examples:
        assert A2full(f,g,w,p) and f[0]*f[-1]*g[0]*g[-1]%p
        assert all(len(rank(cols(v,p),p)[0])==6 for v in (f,g))
        assert B([0]+[x*pow(i+2,-1,p)%p for i,x in enumerate(f)],g,p)
        observed=[]
        for a,b,node in [(f,g,w),(g,f,(1-w)%p)]:
            S=opposite_moments(b,node,p)
            F,G,_=[over_prime(v,p) for v in equations(S)[1]]
            assert (F.degree(),G.degree())==(7,12)
            ell=[v.numerator*pow(v.denominator,-1,p)%p for v in weights(S)]
            assert not sum(x*y for x,y in zip(a,ell))%p
            gram=int(sp.Matrix(moment_matrix(a,ell)).det())%p
            observed.append((F.gcd(G).degree(),gram))
        assert observed==expected
        print('[M] central deletion control at',p,w,'(prefix gcd degree, quartic determinant)',observed)


def run():
    check_identity()
    deletion_controls()
    p=1013; node=Fraction(2,3); w=2*pow(3,-1,p)%p
    pair=[]
    for flip in (False,True):
        mon,M,N=matrices(node,flip)
        pair.append(shape(mon,residue(M,N,688,p),p))
    f,g=pair
    assert A2full(f,g,w,p)
    for a,b,x in [(f,g,w),(g,f,(1-w)%p)]:
        S=opposite_moments(b,x,p);ell=weights(S)
        mod=lambda z:int(z.numerator)*pow(int(z.denominator),-1,p)%p
        ell=list(map(mod,ell))
        assert not sum(i*j for i,j in zip(a,ell))%p
        gram=int(sp.Matrix(moment_matrix(a,ell)).det())%p
        P,T=[over_prime(v,p) for v in quartic_polynomials(a,S)]
        assert gram and int(P.resultant(T))%p==pow(a[-1],5,p)*gram%p
        F,B,_=[over_prime(v,p) for v in equations(S)[1]]
        assert (F.degree(),B.degree(),F.gcd(B).degree())==(7,12,0)
        print('[X] residual degree-40 place, nonzero quartic determinant and prefix resultant',gram,int(F.resultant(B))%p)
    check_pencil(w,p,f,g)
    # Exact integer coefficient controls for a finite root and a collision.
    for roots in ([1,2,3,4],[1,1,2,3]):
        x=sp.Symbol('x')
        a=[int(v) for v in reversed(sp.Poly(sp.prod(x-r for r in roots),x).all_coeffs())]
        ell=[sum(r**i for r in roots[1:]) for i in range(5)]
        assert sum(i*j for i,j in zip(a,ell))==0
        assert not sp.Matrix(moment_matrix(a,ell)).det()
    print('[X] quartic zero controls include a repeated root')


if __name__=='__main__':run()
