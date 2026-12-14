"""Bigraded Macaulay test. Quotient first by the common quartic minors."""
import ctypes as C
import itertools as it
from collections import defaultdict
import math
import os
import numpy as np
from numpy.ctypeslib import ndpointer
from certificate import K, common, integer_poly, moments, mons

P=1009
lib=C.CDLL(os.environ['QUOTIENT_LIB'])
arr=ndpointer(dtype=np.uint64,flags='C_CONTIGUOUS')
for name,num,ns in [('rref',1,3),('rowrank',1,3),('mul',3,4)]:
    getattr(lib,name).argtypes=[arr]*num+[C.c_long]*ns
    getattr(lib,name).restype=C.c_long if name!='mul' else None

def zeros(*dims): return np.zeros(dims,dtype=np.uint64)
def product(a,b):
    c=zeros(len(a),b.shape[1])
    lib.mul(c,np.ascontiguousarray(a),np.ascontiguousarray(b),*a.shape,b.shape[1],P)
    return c
def mod(a): return int(a.numerator)*pow(int(a.denominator),-1,P)%P

def quotient(m,D):
    maps=[]
    dims=[1]
    for d in range(1,D+1):
        last=dims[-1]
        ns=5*last
        rows=[]
        if d>=2:
            prev=maps[-1]
            for i,j in it.combinations(range(5),2):
                v=zeros(dims[-2],ns)
                v[:,i*last:(i+1)*last]=prev[j]
                v[:,j*last:(j+1)*last]=(P-prev[i])%P
                rows.append(v)
        if d==4:
            for g in m:
                v=zeros(1,ns)
                for e,a in g.items():
                    ids=[j for j in range(5) for _ in range(e[j])]
                    z=np.array([[1]],dtype=np.uint64)
                    for i,j in enumerate(ids[:-1]): z=product(z,maps[i][j])
                    b=ids[-1]*last
                    v[:,b:b+last]=(v[:,b:b+last]+(a%P)*z)%P
                rows.append(v)
        rel=np.vstack(rows) if rows else zeros(0,ns)
        r=lib.rref(rel,len(rel),ns,P)
        piv=np.argmax(rel[:r]!=0,axis=1).tolist() if r else []
        assert piv==sorted(set(piv))
        free=np.setdiff1d(np.arange(ns),piv).astype(int)
        B=zeros(ns,len(free))
        B[free,np.arange(len(free))]=1
        if r: B[piv,:]=(P-rel[:r,free])%P
        maps.append(B.reshape((5,last,len(free))))
        dims.append(len(free))
    return dims,maps


# A bihomogeneous expression is kept as straight-line products of linear
# moment forms and binary forms. In the affine notation X=u/v, homogenize
# H_j=v*n_(j+1)-u*n_j; the Python index records the exponent of u.
def lin(k): return ('n',k)
def plus(*terms): return ('+',terms)
def times(*terms): return ('*',terms)
def scale(a,g): return ('s',int(a),g)
def H(j): return ('h',j)

def mixed_equations():
    h=[None]+[H(j) for j in range(1,6)]
    def minor(a,b,c,d): return plus(times(a,b),scale(-1,times(c,d)))
    D=minor(h[1],h[3],h[2],h[2]); S=minor(h[1],h[4],h[2],h[3]); T=minor(h[2],h[4],h[3],h[3])
    first=plus(times(D,h[5]),scale(-1,times(S,h[4])),times(T,h[3]))
    # Scale absorbed: H_j has the II-alpha shape n_(j+1)/(j+1).
    def lift(rel):
        terms=[]
        for e,a in rel.items():
            factors=[h[j+1] for j,n in enumerate(e) for _ in range(n)]
            terms.append(scale(a*math.prod((i+2)**n for i,n in enumerate(e)),times(*factors)))
        return plus(*terms)
    A=plus(scale(6,times(D,h[5])),scale(-10,times(T,h[3])))
    B=plus(scale(-15,times(D,h[4])),scale(10,times(S,h[3])))
    G=plus(scale(4,times(D,lin(6))),scale(-6,times(S,lin(5))),scale(10,times(T,lin(4))))
    E=plus(scale(-3,times(D,lin(5))),scale(5,times(S,lin(4))),scale(-10,times(T,lin(3))))
    mixed=minor(A,E,B,G)
    norm=plus(times(D,G,G),times(S,G,E),times(T,E,E))
    # Quartic generators modulo cubic multiples.
    from implicit import independent_relations
    rels=independent_relations("IIa",4)
    quartic=next(r for r in rels if sum(next(iter(r)))==4)
    return [(first,3,3),(lift(quartic),4,4),(mixed,6,5),(norm,8,6)]


def mat_coefficients(expr,start,ms):
    # Entries are computed only at the specified pair of adjacent degrees.
    cache={}
    def act(q,k):
        key=(q,k)
        if key in cache:return cache[key]
        op=q[0]
        if op=='n': z=([ms[k][q[1]]],k+1)
        if op=='h': z=([ms[k][q[1]+1],(P-ms[k][q[1]])%P],k+1)
        if op=='s':
            x,end=act(q[2],k)
            z=([(a*(q[1]%P))%P for a in x],end)
        if op=='+':
            vs=[act(a,k) for a in q[1]]
            z=([sum(b)%P for b in zip(*(a for a,end in vs))],vs[0][1])
        if op=='*':
            acc,end=act(q[1][0],k)
            for v in q[1][1:]:
                bs,end=act(v,end)
                cs=[zeros(len(acc[0]),bs[0].shape[1]) for _ in range(len(acc)+len(bs)-1)]
                for i,a in enumerate(acc):
                    for j,b in enumerate(bs):
                        cs[i+j]+=product(a,b)
                acc=[a%P for a in cs]
            z=(acc,end)
        cache[key]=z
        return z
    return act(expr,start)


def test(D,T,eqs,kernel=K):
    dims,maps=quotient([integer_poly(g) for g in common(kernel)],D)
    # Physical moment maps B(J^2 f,t^j).
    weights=[[mod(m.get(tuple(int(i==j) for i in range(5)),0)) for j in range(5)] for m in moments()]
    ms=[[(sum((v*a for v,a in zip(w,L))))%P for w in weights] for L in maps]
    n=dims[D]*(T+1)
    nr=sum(dims[D-d]*(T-t+1) for q,d,t in eqs)
    print("mixed II-beta: bidegree",D,T,"quotient dimensions",dims,"matrix",nr,n,flush=True)
    assert nr*n<28000000
    M=zeros(nr,n); row=0
    for q,d,t in eqs:
        coeff,end=mat_coefficients(q,D-d,ms)
        assert end==D and len(coeff)==t+1
        sz=len(coeff[0])
        for k in range(T-t+1):
            for j,a in enumerate(coeff): M[row:row+sz,(k+j)*dims[D]:(k+j+1)*dims[D]]=a
            row+=sz
    assert row==nr
    r=lib.rowrank(M,nr,n,P)
    print("projected rank",r,"of",n,flush=True)
    if r==n:
        print("uncompressed homogeneous matrix: full column rank",len(mons(D))*(T+1))
    return r==n

if __name__=='__main__':
    import sys
    assert test(int(sys.argv[1]),int(sys.argv[2]),mixed_equations())
