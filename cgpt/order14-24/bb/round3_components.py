"""Degrees for the generic-line component list on the ordinary first pivot."""
import re
from ordinary_rank import interpolate, matrix, stage
from late_pivots import determinant_data
from algebra import cof
from shape import a,b
from functools import reduce
from iib_shape import witness


def total(f):
    if not f:return -1
    return max(sum(int(d or '1') for d in re.findall(r'[ab](?:\^(\d+))?',m))
               for m in str(f).replace(' - ',' + ').split(' + '))


def run():
    E,_,_,n,_=determinant_data()
    minors=[interpolate(lambda d:cof(matrix(d)[1:])[j],3) for j in range(4)]
    assert [len(v)-1 for v in minors]==[2,2,3,2]
    assert [max(map(total,v)) for v in minors]==[27]*4
    assert max(map(total,E))==13 and len(E)==4
    assert max(map(total,n))==9
    common=reduce(lambda f,h:f.gcd(h),sum(minors,[]))
    assert not (common-a**8*(a-1)**3*b**5)
    minors=[[v/common for v in row] for row in minors]
    ncommon=reduce(lambda f,h:f.gcd(h),n)
    assert not (ncommon-a*(a-1))
    assert max(total(v/ncommon) for v in n)==7
    assert max(total(v) for row in minors for v in row)==11
    # n0 uses D*t as the denominator. Use no shape-dependent content division.
    # Every entry of the homogeneous n-vector has bidegree <= (18,3)
    # in generic-line parameter X and D. P and Q are the unscaled rows.
    deg_P=(18,3,6)
    deg_Q=(29,6,7)
    deg_R=tuple(7*deg_P[j]+6*deg_Q[j] for j in (0,1))
    deg_H=3*deg_R[0]+13*deg_R[1]
    assert deg_H==1641
    k,X=2,2
    ok=witness('first-pivot norm',n,1009,k,X)
    assert ok
    print('[P,X] generic-line degrees (X,D,c), P',deg_P,'Q',deg_Q,
          'scale resultant (X,D)',deg_R,'node norm X-degree at most',deg_H)
    print('[P] factor the node norm over Q(m,b), then retained cubic gcds, then scale gcds of degree at most six')


if __name__=='__main__':run()
