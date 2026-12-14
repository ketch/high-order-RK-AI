"""Evaluate the global norm of the reduced common-quartic test on the degree-40 cover."""
import os
import ctypes as ct
from fractions import Fraction
from math import factorial

import numpy as np
import sympy as sp
from a2_round3 import pencil, moment_matrix
from a2_hyper import coefficients
from central_matrix import global_forms
import algebra_mod as ar

# Common hyperplane for dehomogenizing either shape; the primitive element
# is a second linear form in the left shape, divided by this common hyperplane.
h=(1,3,-4,7,13)
y=(5,-2,9,4,-7)
partners=[[1,-14,56,-84,42],[1,-16,72,-120,66],[1,-18,90,-165,99],
          [1,-20,110,-220,143],[1,-22,132,-286,Fraction(1001,5)]]
def rational_mod(a,p):
    a=Fraction(a)
    return a.numerator*pow(a.denominator,-1,p)%p

def interpolation_rows(samples,p):
    # Convert values at 0,...,d to ordinary powers so Horner works at any node.
    M=sp.Matrix([[s**j for j in range(len(samples))] for s in range(len(samples))]).inv()
    return np.array([sum(rational_mod(a,p)*v for a,v in zip(row,samples))%p for row in M.tolist()],dtype=np.int64)

def generators(p):
    blocks=[]; hyper=[]
    for w in range(6):
        top,lo=pencil(w)
        red=lambda z:np.array([[a%p for a in row] for row in z],dtype=np.int64)
        top=red(top);lo={ij:red(z) for ij,z in lo.items()}
        ff=[sum(h[j]*lo[i,j] for j in range(5)) for i in range(5)]
        gg=[sum(h[i]*lo[i,j] for i in range(5)) for j in range(5)]
        blocks.append(np.vstack([top,sum(a*b for a,b in zip(h,ff)),sum(a*b for a,b in zip(y,ff)),*ff,*gg])%p)
        if w<5:
            rows=coefficients(global_forms(w))
            hyper.append(np.array([[sum(a*b for a,b in zip(h,z))%p for z in r] for r in rows],dtype=np.int64))
    return interpolation_rows(blocks,p),interpolation_rows(hyper,p)


def evaluate(co,x,p):
    acc=co[-1]
    for row in co[-2::-1]:acc=(x*acc+row)%p
    return np.ascontiguousarray(acc)

class Sampler:
    def __init__(self,p):
        self.collisions=[]
        self.p=p
        self.lib=ct.CDLL(os.environ['A2_NORM_LIB'])
        ptr=ct.c_void_p; word=ct.c_ulong
        for name,ret,args in [('hyper_det',word,[ptr,word]),('fibre',ct.c_int,[ptr,ptr,word,ptr]),
                              ('poly_norm',word,[ptr,ptr]),('interpolate',None,[ptr,ptr,ct.c_long,word,ptr])]:
            fn=getattr(self.lib,name);fn.restype=ret;fn.argtypes=args
        self.rows,self.hyper=generators(p)
        roots=[]
        for j,g in enumerate(partners):
            for f in [[int(i==j) for i in range(5)],g]:
                dot=lambda a:rational_mod(sum(i*b for i,b in zip(f,a)),p)
                roots.append(dot(y)*pow(dot(h),-1,p)%p)
        self.roots=np.array(roots,dtype=np.uint64)
        ar.init(p)
        self.mom=[[(Fraction(factorial(i)*factorial(j+1),factorial(i+j+2)),
                    Fraction(factorial(i)*factorial(j),factorial(i+j+1)))
                   for j in range(1,6)] for i in range(3,8)]

    def hyperplane(self,x):
        p=self.p;M=evaluate(self.hyper,x,p)
        return self.lib.hyper_det(M.ctypes.data,p)*pow(pow(x,30,p)*pow(x-1,20,p),-1,p)%p

    def field(self,w):
        p=self.p;rows=evaluate(self.rows,w,p)
        out=np.empty((11,40),dtype=np.uint64)
        status=self.lib.fibre(rows.ctypes.data,self.roots.ctypes.data,p,out.ctypes.data)
        if status<0:self.collisions.append(w)
        if status!=1:return
        def poly(v):return ar.read(' '.join(map(str,v)))
        m=poly([*out[0],1]);ar.set_ring(m)
        return m,[poly(v) for v in out[1:6]],[poly(v) for v in out[6:]]

    def quartic(self,w,f,g):
        p=self.p
        ell=[sum(z*rational_mod((a-(1-w)*b)/((i+2)*(i+3)),p) for z,(a,b) in zip(g,row))
             for i,row in enumerate(self.mom)]
        assert not sum(v*z for v,z in zip(f,ell))
        mat=moment_matrix(f,ell)
        from itertools import permutations
        val=ar.elt(0)
        for perm in permutations(range(4)):
            t=mat[0][perm[0]]
            for i in range(1,4):t=t*mat[i][perm[i]]
            val=val-t if sum(a>b for i,a in enumerate(perm) for b in perm[i+1:])%2 else val+t
        return self.lib.poly_norm(ar.current.p,val.p)

    def interpolate(self,xs,ys):
        x=np.array(xs,dtype=np.uint64);v=np.array(ys,dtype=np.uint64);out=np.empty_like(x)
        self.lib.interpolate(x.ctypes.data,v.ctypes.data,len(x),self.p,out.ctypes.data)
        return [int(z) for z in out]

def run():
    p=65537
    degree=910
    table=Sampler(p)
    xs,ys=[],[]
    for w in range(2,p):
        field=table.field(w)
        if field is None:
            continue
        _,f,g=field
        a,b=table.hyperplane((1-w)%p),table.hyperplane(w)
        assert a*b%p
        val=table.quartic(w,f,g)*a**2*b**4%p
        xs.append(w)
        ys.append(val)
        if len(xs)==degree+5:
            break
    assert len(xs)==degree+5
    co=table.interpolate(xs[:degree+1],ys[:degree+1])
    x=sp.Symbol('w')
    P=sp.Poly.from_list(co[::-1],x,modulus=p)
    assert P.degree()==degree
    for w,v in zip(xs[degree+1:],ys[degree+1:]):
        assert int(P.eval(w))%p==v
    # Compose by Horner over the prime field to avoid large integer coefficients.
    refl=P.compose(sp.Poly(1-x,x,modulus=p))
    shared=P.gcd(refl)
    half=2*x-1
    quart=66*x**4-132*x**3+84*x*x-18*x+1
    forced=sp.Poly(half**10*quart**2,x,modulus=p)
    assert shared==forced.monic()
    boundary=sp.Poly(half*quart,x,modulus=p)
    assert P.exquo(forced).gcd(boundary).degree()==0
    assert next(i for i,c in enumerate(co) if c)==244
    print('[M] nodes rejected by moving/constant separation',table.collisions)
    print('[X] degree-910 rational divisor norm modulo 65537 from 911 distinct unit fibres; four additional checks')
    print('[X] reflected gcd degree 18 = (2w-1)^10 (66w^4-132w^3+84w^2-18w+1)^2 up to a unit')
    print('[X] exact boundary lower bounds exhaust the gcd and the entire left multiplicity over these nodes')
    print('[X] left norm has 244 zero roots with multiplicity at this prime; all 666 slots away from zero accounted for')


if __name__=='__main__':
    run()
