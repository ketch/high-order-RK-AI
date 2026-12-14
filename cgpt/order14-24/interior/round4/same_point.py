"""Opposite-end norms and deletion controls, using Euclidean resultants in the fibre."""
from fractions import Fraction
from math import factorial
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'last_pair'))
from a2_global_norm import Sampler
from a2_rank_circuit import interpolate
from a2_round3 import weights,moment_matrix
from a2_quartic_sections import gram
import algebra_mod as ar

def minor3(rows):
    a,b,c=rows
    return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3]) for i in range(3))

def alternating_minors(rows):
    return [(-1)**i*minor3([r[:i]+r[i+1:] for r in rows]) for i in range(4)]

def det4(rows):
    return sum(a*b for a,b in zip(rows[0],alternating_minors(rows[1:])))

def moments(shape,other_node):
    return [sum(a*(gram(i,j+1)-other_node*gram(i,j)) for j,a in enumerate(shape,1))
            for i in range(1,8)]

def resultant(f,g):
    one=ar.elt(1)
    result=one
    while len(g)>1:
        m,n=len(f)-1,len(g)-1
        r=ar.remainder(f,g)
        if not r:return 0*one
        result=result*((-1)**(m*n))*g[-1]**(m+1-len(r))
        f,g=g,r
    return result*g[0]**(len(f)-1)

def invariant(S):
    one=ar.elt(1)
    samples=[[] for _ in range(4)]
    for x in range(13):
        H=[a-x*b for a,b in zip(S[1:],S)]
        P=alternating_minors([H[k:k+4] for k in range(3)])
        def moment(r,l,j):
            return sum(a*r[i+l+j-1]*Fraction(factorial(i+l),factorial(i+l+j))
                       for i,a in enumerate(P))
        D,E=2*moment(S,2,2),moment(S,1,2)
        if x<4:samples[0].append(D);samples[1].append(E)
        if x<8:samples[2].append(D*moment(H,1,1)-2*E*moment(H,2,1))
        samples[3].append(((P[3]*D+P[2]*E)*D+P[1]*E**2)*D+P[0]*E**3)
    d,e,F,B=[interpolate(v,one) for v in samples]
    # The Euclidean algorithm is run at full prescribed degree on this chart.
    for v in (d,e,F,B):v[-1].inv()
    return resultant(F,B)/(resultant(d,e)**3*det4([S[i:i+4] for i in range(4)])**15)

def values(table,w):
    p=table.p
    result=table.field(w)
    if result is None:return
    _,f,g=result
    left=weights(moments(g,1-w))
    assert not sum(x*y for x,y in zip(f,left))
    Q=det4(moment_matrix(f,left))
    I=invariant(moments(f,w))
    J=invariant(moments(g,1-w))
    a,b=table.hyperplane((1-w)%p),table.hyperplane(w)
    assert a*b
    fac=pow(a,69,p)*pow(b,4,p)%p
    def norm(v):
        return table.lib.poly_norm(ar.current.p,v.p)
    return ([fac*norm(Q+z*I)%p for z in (1,2)]
            +[pow(a*b,69,p)*norm(J+z*I)%p for z in (1,2)]
            +[pow(a,2,p)*pow(b,69,p)*norm(Q+z*J)%p for z in (1,2)]
            +[pow(a,2,p)*pow(b,4,p)*norm(Q)%p]
            +[pow(b,69,p)*norm(J)%p])

def batch(start,end,out):
    t=Sampler(1000003)
    accepted=0
    with open(out,'w') as fh:
        for w in range(start,end):
            try: vals=values(t,w)
            except (ZeroDivisionError,ar.Split):vals=None
            if vals is not None:
                print(w,*vals,file=fh);accepted+=1
    print('[M] same-point norms at',start,'through',end-1,'accepted',accepted,'constant collisions',t.collisions,flush=True)

def verify(files):
    import ctypes as ct
    import numpy as np
    import os
    data=[list(map(int,r.split())) for f in files for r in Path(f).read_text().splitlines()]
    data.sort()
    p=1000003
    assert len(set(r[0] for r in data))==len(data)>20011
    lib=ct.CDLL(os.environ['A2_NORM_LIB'])
    lib.interpolate.argtypes=[ct.c_void_p,ct.c_void_p,ct.c_long,ct.c_ulong,ct.c_void_p]
    lib.interpolate.restype=None
    lib.compare_gcd.argtypes=[ct.c_void_p,ct.c_void_p,ct.c_long,ct.c_void_p,ct.c_long,ct.c_ulong]
    lib.compare_gcd.restype=ct.c_int
    # Six disjoint unused nodes check every interpolant at its own degree bound.
    def coefficients(j,d):
        xs=np.array([r[0] for r in data[:d+1]],dtype=np.uint64)
        ys=np.array([r[j] for r in data[:d+1]],dtype=np.uint64);out=np.empty_like(xs)
        lib.interpolate(xs.ctypes.data,ys.ctypes.data,d+1,p,out.ctypes.data)
        assert out[-1]
        for row in data[-6:]:
            assert row[0]>xs[-1]
            val=0
            for c in reversed(out):val=(val*row[0]+int(c))%p
            assert val==row[j]
        return out
    def check(first,degree,expected,label):
        f=coefficients(first,degree);g=coefficients(first+1,degree)
        assert lib.compare_gcd(f.ctypes.data,g.ctypes.data,len(f),expected.ctypes.data,len(expected),p)
        print('[M]',label,'both degrees',degree,'gcd degree',len(expected)-1,'six further evaluations')
    from math import comb
    mixed=np.zeros(241,dtype=np.uint64);mixed[-1]=1
    regular=np.zeros(1667,dtype=np.uint64)
    for i in range(834):regular[833+i]=(-1)**(833-i)*comb(833,i)%p
    check(1,11885,mixed,'mixed, gcd w^240')
    check(3,20010,regular,'regular, gcd w^833 (w-1)^833')
    check(5,11635,coefficients(7,910),'same-end positive control, gcd NQ')
    # Deleting the reflected regular cut leaves the full left divisor.
    prefix=coefficients(8,11385)
    assert next(i for i,v in enumerate(prefix) if v)==1756
    print('[M] deleting the reflected regular cut leaves the full degree-11385 left norm; '
          'order 1756 at zero and six extra evaluations')

if __name__=='__main__':
    if sys.argv[1]=='verify':verify(sys.argv[2:])
    else:batch(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])
