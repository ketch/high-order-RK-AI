"""I-alpha at the opposite end of an uncoupled endpoint pair, F2."""
import sympy as S
from fractions import Fraction as Q
from math import factorial
from endpoint_opening import b,k,curve,coefficients
from beta_norm import call,exclusion

def eqs(m):
    R,B,K,Z=S.polys.rings.ring('b,k,z',S.QQ)
    f=[R.from_expr(S.sympify(a)) for a in coefficients(m)]
    def moment(i,j,d,a=0):
        return Q(factorial(i)*factorial(i+d+a)*factorial(j),
                 factorial(i+d)*factorial(i+d+a+j+1))
    def form(j,d,a=0):
        return sum((v*moment(i,j,d,a) for i,v in enumerate(f) if v),R.zero)
    P=[form(j,1,1)*Q(1,j*(j-1)) for j in range(3,7)]
    V=[form(j,1)*Q(1,j*(j-1)) for j in range(3,7)]
    A=[q-Z*p for p,q in zip(P,P[1:])]
    B=[q-Z*p for p,q in zip(V,V[1:])]
    H=form(4,4)-2*Z*form(3,4)+Z**2*form(2,4)
    eq=[H]+[A[i]*B[j]-A[j]*B[i] for i,j in ((0,1),(0,2),(1,2))]
    return [e.clear_denoms()[1].primitive()[1] for e in eq]
def check(m):
    P=curve(m);E=eqs(m); G=None
    for i,j in ((0,1),(0,2),(0,3),(1,2)):
        counts,v,d=call(P,E[i],E[j])
        if G is None:
            assert v.degree()==d;first=G=v;common=counts
        else:G=G.gcd(v);common=list(map(min,counts,common))
        print('  I-alpha F2',m,'pair',i,j,'residual gcd degree',G.degree(),flush=True)
        if G.degree()==0:break
    print('  possible boundary factors',[(i-5,n) for i,n in enumerate(common) if n],flush=True)
    exclusion(m,G,common,first)
    return G,common
if __name__=='__main__':
    for m in (1,2):check(m)
