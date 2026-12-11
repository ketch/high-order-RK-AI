"""Rank on the two-dimensional reflected quintic tail, in the F2 case."""
import math,itertools as it
import sympy as S
from fractions import Fraction as F
from endpoint_opening import b,k,curve,coefficients
from beta_norm import call,exclusion
from implicit import independent_relations
def rows(m):
    R,B,K,Z=S.polys.rings.ring('b,k,z',S.QQ)
    f=[R.from_expr(S.sympify(a)) for a in coefficients(m)]
    def form(j,d,a=0):
        return sum((v*F(math.factorial(i)*math.factorial(i+d+a)*math.factorial(j),
                        math.factorial(i+d)*math.factorial(i+d+a+j+1))
                    for i,v in enumerate(f) if v),R.zero)
    n=[form(j,1,1)-Z*form(j,1) for j in range(7)]
    return n,[n[1:6],n[2:7],[n[j+1]*F(1,j+1) for j in range(1,6)],
              [form(j,3) for j in range(1,6)]]
def det(A):
    if len(A)==1:return A[0][0]
    return sum((-1)**j*c*det([r[:j]+r[j+1:] for r in A[1:]]) for j,c in enumerate(A[0]))
def eqs(m,state):
    n,M=rows(m)
    A=[sum(int(v)*math.prod(a**d for a,d in zip(n[2:7],idx)) for idx,v in form.items())
       for form in independent_relations(state,4)]
    D=[det([[row[i] for i in ix] for row in M]) for ix in it.combinations(range(5),4)]
    return [f.clear_denoms()[1].primitive()[1] for f in A+D]
def check(m,state):
    eq=eqs(m,state); P=curve(m);G=None
    for i,j in ((0,1),(0,2),(1,3),(0,4),(1,5)):
        counts,v,d=call(P,eq[i],eq[j])
        if G is None:
            assert v.degree()==d; first=G=v;common=counts
        else:G=G.gcd(v);common=list(map(min,counts,common))
        print(' ',state,'F2',m,'pair',i,j,'residual gcd degree',G.degree(),flush=True)
        if G.degree()==0:break
    print('  possible boundary factors',[(i-5,n) for i,n in enumerate(common) if n],flush=True)
    exclusion(m,G,common,first)
    return G,common
if __name__=='__main__':
    import sys
    check(int(sys.argv[1]),sys.argv[2])
