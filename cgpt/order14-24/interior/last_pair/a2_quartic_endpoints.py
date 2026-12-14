"""Exact affine endpoint certificates for the eleven-generator double-quartic input."""
from itertools import combinations, combinations_with_replacement
from functools import cache
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess

import ctypes as ct
import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from sympy.polys.agca.extensions import MonogenicFiniteExtension

from a2_quartic_sections import matrix as square, inputs, save, pol
from a2_quartic_tensor import matrix as rectangular
from a2_quartic_boundary import kernel
from algebra import linear_places


def projection(seed):
    # w=1, with G as interpolation variable. Four by four minors have degree <=4.
    samples = [square(1, lambda _, G=G: G, seed) for G in range(5)]
    differences = []
    while samples:
        differences.extend(samples[0])
        samples = [[[b-a for a,b in zip(r,s)] for r,s in zip(U,V)]
                   for U,V in zip(samples,samples[1:])]
    with TemporaryDirectory(dir=os.environ.get('TMPDIR','.')) as tmp:
        path = Path(tmp)/'endpoint'
        save(differences,path)
        return pol(subprocess.check_output([os.environ['SECTION_DET'],str(path),'70','280','4'],text=True).strip())


def dual(forms):
    # Eliminate the five coefficients of g. The resulting minor rows are quintics in q.
    units = [6**i for i in range(4)]
    mons = list(combinations_with_replacement(range(4),5))

    @cache
    def minor(rows,cols):
        if not rows:
            return {0:1}
        out = {}
        for j,col in enumerate(cols):
            for m,a in minor(rows[:-1],cols[:j]+cols[j+1:]).items():
                for u,b in zip(units,forms[rows[-1]][col]):
                    out[m+u] = out.get(m+u,0) + (-1)**j*a*b
        return out

    labels = [sum(units[j] for j in m) for m in mons]
    return [[v.get(m,0) for m in labels] for rows in combinations(range(9),5)
            for v in [minor(rows,tuple(range(5)))]], mons


def unit_rows(M,mons,targets):
    R, den, pivots = DomainMatrix.from_list(M,sp.ZZ).rref_den()
    assert den
    for target in targets:
        col = mons.index(target)
        row = R.to_list()[pivots.index(col)]
        assert row[col] == den and sum(bool(x) for x in row)==1
    return len(pivots)


def run():
    a = pol('a')
    partners = [[1,-16,72,-120,66],[1,-18,90,-165,99],
                [1,-20,110,-220,143],[5,-110,660,-1430,1001]]
    def polynomial(v):
        return sum(z*a**i for i,z in enumerate(v))
    P,Q = projection(2),projection(3)
    common = P.gcd(Q)
    expected = a**20*(a-1)**18
    for j,v in enumerate(partners):
        expected *= polynomial(v)**(1 if j==0 else 2)
    assert common.deg()==expected.deg() and not expected.rem(common)
    print('[X] w=1 one-end projection degrees',P.deg()[0],Q.deg()[0],
          'gcd degree',common.deg()[0],'; G=0,1 and four quartic orbits')

    M,mons = dual(inputs(1,0))
    r = unit_rows(M, mons, [(0,3,3,3,3)])
    M = rectangular(inputs(1,1))
    mons = list(combinations_with_replacement(range(5),4))
    s = unit_rows(M, mons, [(0,4,4,4),(1,4,4,4)])
    print('[X] G=0,1 exact row ranks',r,s,'force q1*q4^4=0 or g1*g5^3=g2*g5^3=0')

    x = sp.Symbol('x')
    for j,v in enumerate(partners,1):
        L = sp.Poly(sum(c*x**i for i,c in enumerate(v)),x,domain=sp.QQ)
        assert L.is_irreducible
        K = MonogenicFiniteExtension(L.monic())
        G = K.convert(x)
        q = [K.convert(v[-1])]
        for c in v[-2:0:-1]:
            q.insert(0,K.convert(c)+G*q[0])
        assert -G*q[0]==K.convert(v[0])
        # q is the synthetic quotient of the chosen partner by t-G.
        cols = [[sum(K.convert(z)*u for z,u in zip(row,q)) for row in T]
                for T in inputs(1,x)]
        g, = kernel(cols,K)
        support = [i for i,z in enumerate(g,1) if z]
        assert support==[j,j+1]
        p,t = next((int(p),v0) for p in sp.primerange(1009,1500)
                   for v0 in linear_places(polynomial(v),int(p)))
        M = np.array([[z%p for z in row] for row in rectangular(inputs(1,t))],dtype=np.uint64)
        lib = ct.CDLL(os.environ['QUOTIENT_LIB'])
        lib.rref.argtypes = [ct.c_void_p,ct.c_long,ct.c_long,ct.c_long]
        lib.rref.restype = ct.c_long
        assert lib.rref(M.ctypes.data,*M.shape,p)==69
        print('[X] quartic',j,'simple place',p,t,'rank >=69 of 70; unique projective g has support',support)
    print('[P,X] both endpoint fibres of the original outer chart excluded by reflection')


if __name__=='__main__':
    run()
