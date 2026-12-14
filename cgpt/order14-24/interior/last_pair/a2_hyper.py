"""Uniform endpoint divisors for the A2 hyperplane resultant."""
from a2_sections import base
from central_matrix import global_forms
from itertools import combinations, combinations_with_replacement
from functools import lru_cache
import ctypes as ct
import os, sys
import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix

def coefficients(forms):
    units=[8**i for i in range(5)]
    mons=[sum(v) for v in combinations_with_replacement(units,4)]
    @lru_cache(None)
    def minor(rows,cols):
        if not rows:return {0:1}
        row,*rest=rows;out={}
        for j,col in enumerate(cols):
            for m,h in minor(tuple(rest),cols[:j]+cols[j+1:]).items():
                for u,c in zip(units,forms[row][col]):
                    out[m+u]=out.get(m+u,0)+(-1)**j*c*h
        return out
    result=[]
    for rows in combinations(range(8),4):
        co=[minor(rows,tuple(k for k in range(5) if k!=j)) for j in range(5)]
        result.append([[(-1)**i*co[i].get(m,0) for i in range(5)] for m in mons])
    return result

def endpoint_jets(w0):
    # Four linear rows in each minor. Interpolate its five integer Taylor
    # coefficients, using the same five specializations for every entry.
    blocks=[coefficients(global_forms(w0+w)) for w in range(5)]
    I=sp.Matrix([[w**j for j in range(5)] for w in range(5)]).inv()*24
    assert all(q.is_Integer for q in I)
    def coefficient(j,h,i,k):
        v=sum(int(I[j,w])*blocks[w][i][k][h] for w in range(5))
        assert v%24==0
        return v//24
    return [[[[coefficient(j,h,i,k) for k in range(70)] for i in range(70)]
             for h in range(5)] for j in range(5)]

def nullspace(M):
    # A prime selects independent rows; the returned vectors have integer
    # entries and are multiplied back by every original coefficient row.
    p=1009
    lib=ct.CDLL(os.environ['QUOTIENT_LIB'])
    lib.rref.argtypes=[ct.POINTER(ct.c_uint64),ct.c_long,ct.c_long,ct.c_long]
    lib.rref.restype=ct.c_long
    T=np.array([[v%p for v in row] for row in M],dtype=np.uint64).T.copy()
    rank=lib.rref(T.ctypes.data_as(ct.POINTER(ct.c_uint64)),len(T),len(T[0]),p)
    piv=[next(i for i,v in enumerate(row) if v) for row in T[:rank]]
    if rank==len(T):return [],[]
    red,ind=DomainMatrix.from_Matrix(sp.Matrix([M[i] for i in piv])).to_field().rref()
    free=sorted(set(range(len(T)))-set(ind));red=red.to_Matrix()
    basis=[]
    for j in free:
        v=[sp.Rational(0)]*len(T);v[j]=sp.Rational(1)
        for t,i in enumerate(ind):v[i]=-red[t,j]
        den=sp.ilcm(*[u.q for u in v]);v=[int(den*u) for u in v]
        assert all(not sum(a*b for a,b in zip(row,v) if a and b) for row in M)
        basis.append(v)
    return basis,free

def run(w0):
    Q=endpoint_jets(w0);steps=[]
    while True:
        vectors,piv=nullspace([r for M in Q[0] for r in M])
        if not vectors:break
        steps.append(len(vectors))
        # Replacing the free columns has nonzero constant determinant, since
        # the corresponding rows of the kernel matrix form a diagonal matrix.
        # Divide each replaced column by w-w0 (ascending coefficient order).
        for d in range(len(Q)):
            for h in range(5):
                N=Q[d+1][h] if d+1<len(Q) else [[0]*70]*70
                for j,row in enumerate(Q[d][h]):
                    src=N[j]
                    for q,v in zip(piv,vectors):
                        row[q]=sum(a*b for a,b in zip(src,v) if a and b)
    assert steps==([9,8,6,4,2,1] if w0==0 else [7,6,4,2,1])
    print('[X] all central hyperplanes, w =',w0,'integer kernel dimensions',steps,'uniform determinant multiplicity at least',sum(steps))

def control():
    # A unit determinant proves that the universal hyperplane polynomial is nonzero.
    A=coefficients(global_forms(2));z=17;p=1009
    M=[[sum(v*z**i for i,v in enumerate(entry)) for entry in row] for row in A]
    basis,piv=nullspace(M);assert not basis
    # Removing the extra hyperplane leaves the known central pair over this field.
    from central_matrix import matrices
    from central_slice import shape,residue
    from rational import A2full
    w=2*pow(3,-1,1013)%1013
    fg=[]
    for side in (False,True):
        mons,D,E=matrices(w,side,global_units=True)
        # Projection value 688 uses the same two unscaled random auxiliary forms.
        fg.append(shape(mons,residue(D,E,688,1013),1013))
    assert all(fg) and A2full(*fg,w,1013)
    g=fg[1];h=[g[1],-g[0],0,0,0]
    # Choose a through-point hyperplane at this genuine central pair; the
    # quartic evaluation vector must be killed by the actual restricted matrix.
    ev=[sp.prod(x) for x in combinations_with_replacement(fg[0],4)]
    B=coefficients(global_forms(w))
    assert any(ev) and any(h)
    for r in B:assert sum(m*sum(x*y for x,y in zip(entry,h)) for m,entry in zip(ev,r))%1013==0
    print('[M] through-point central hyperplane kills the quartic evaluation vector; generic matrix at w=2 has full rank')
if __name__=='__main__':
    if sys.argv[1]=='control':control()
    else:run(int(sys.argv[1]))
