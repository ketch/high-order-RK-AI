"""Degree loss and affine-rank stratification over each exceptional II-beta base."""
from shape import *
from exceptional import charts
from algebraic import Fibre
from itertools import combinations
import sympy as S
from functools import reduce

def setup(L,exc):
    # Polynomials in D with coefficients in Q(k)[b]. k lives in the fixed
    # number field specified by L; b is the affine pencil coordinate.
    F=Fibre(L); H=F.ring
    from sympy.polys.rings import ring
    J,d=ring('D',H)
    n=[J.zero]+[J(F.get(v)) for v in stage('IIb',exc)[3]]
    rows=[]
    for j in range(3,7):
        m=j*d*n[j-1]-(j+1)*n[j]
        rows.append([j*((j-1)*d*n[j-2]-(j+1)*n[j-1]),m,-n[j],(j+1)*(n[j]-m)])
    def determinant(R):
        if len(R)==1:return R[0][0]
        return sum(((-1)**j*R[0][j]*determinant([r[:j]+r[j+1:] for r in R[1:]]) for j in range(len(R))),J.zero)
    E=determinant(rows)
    small=[determinant([[rows[i][j] for j in cols] for i in rs]) for rs in combinations(range(4),3) for cols in combinations(range(4),3)]
    rc=stage('IIb',exc)[2];guard=rc*(b if exc[1] else pol(1))
    return F,J,E,small,guard

def run():
    for L,exc in charts():
        F,J,E,small,guard=setup(L,exc)
        z=F.strip(reduce(lambda r,s:r.gcd(s),E.values()),[guard])
        assert z.degree()==0
        small=[v for v in small if v]
        mm=sorted(small,key=lambda v:v.degree())
        assert mm[0].degree()>0
        fixed=F.ring.zero
        for n in mm[1:]:
            proj=mm[0].resultant(n)
            if not proj:continue
            fixed=fixed.gcd(proj)
            if fixed.degree()==0:break
        assert fixed
        fixed=F.strip(fixed,[guard])
        assert fixed.degree()==0
        print('[X] exceptional II-beta',L,'reciprocal',exc[1],'cubic nonzero on every admissible fibre; four-row affine rank at least three everywhere')
if __name__=='__main__':run()
