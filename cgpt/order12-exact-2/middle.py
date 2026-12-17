"""Exclude fields of degree below 24 on the regular repeated-midpoint, free-c11 chart."""
import sympy as S
from tower import C,setup,Base,Extension
import method
import exact_halves as H
import half_flint as B
import flint
from math import factorial

def main():
    # B.build supplies unreduced cofactors, so cross-products are polynomial identities.
    b=B.build();N=B.pmul(B.pmul([B.zero,B.one],[-B.one,B.one]),B.pmul([-B.v6,B.one],[-B.C(B.Fraction(1,2)),B.one]))
    primitive=B.J(N);f=b['f5']
    assert len(f)==len(primitive)==6 and f[-1]!=B.zero
    assert all(f[i]*primitive[-1]==f[-1]*primitive[i] for i in range(6))
    print('On the rank chart, the degree-five kernel generator is proportional to J[t(t-1)(t-1/2)(t-v6)].')
    d,t=S.symbols('d t');B0,C0,E0=S.symbols('B C E')
    def pk(k):
        return sum(v*S.Rational(factorial(j)*factorial(k+1),k*(k+1)*factorial(j+k+3)) for j,v in enumerate((E0,C0,B0,1),1))
    A,b=S.linear_eq_to_matrix([pk(i+1)-d*pk(i) for i in [2,3,4]],(B0,C0,E0))
    det=A.det();D=165*d**3-180*d**2+54*d-4
    ratio=S.cancel(det/D);assert ratio.is_Rational and ratio!=0
    replaced=A.copy();replaced[:,0]=b
    assert S.gcd(det,replaced.det())==1 # inconsistent when D=0
    Bc,Cc,Ec=map(S.factor,A.inv()*b)
    g=S.cancel(t**3+Bc*t**2+Cc*t+Ec).as_numer_denom()[0]
    res=S.resultant(g,8*g.subs(t,t/2),t)
    P=S.Poly.from_list(C.p,d).as_expr()
    ratio=S.cancel(res/(D*S.fraction(Ec)[0]*P));assert ratio.is_Rational and ratio!=0
    # The gcd of g(t), 8g(t/2) specializes to a linear polynomial on every root of P.
    subs=S.subresultants(g,S.expand(8*g.subs(t,t/2)),t)
    lin=next(S.Poly(v,t) for v in subs if S.degree(v,t)==1)
    assert S.gcd(lin.LC(),P)==1
    formula=Ec*(6*Bc**2-21*Cc)/(9*Cc**2-7*Ec*Bc-2*Cc*Bc**2)
    n,den=S.cancel(lin.LC()*formula+lin.TC()).as_numer_denom()
    assert S.rem(n,P,d)==0 and S.gcd(den,P)==1
    fP=flint.fmpz_poly(C.p[::-1]);assert fP.factor()==(1,[(fP,1)])
    # The other factor is the numerator of E=-a*(a/2)*x6, nonzero on this chart.
    # The stage-9 functional on tP5 kills J V8 and so factors through the
    # three derivative traces. The determinant with rows (t-z)N,(t-z)tN,tL6'
    # must vanish. method.middle computes the three coefficients of that determinant.
    dd,zz=setup(C);eq=C.evaluator(['quadratic']+[f'linear{i}' for i in range(1,10)],Extension.coerce)
    assert all(v==0 for v in eq({'d':Extension(dd),'z':zz}))
    H.set_field(Extension.coerce)
    mid=method.middle(H,Extension(dd));L,X=method.make_left(H,mid,zz)
    assert all(v==0 for v in H.linear_system(X,H.Q(method.C11)))
    p=101
    def red(x):return flint.nmod(x.numerator%p,p)/flint.nmod(x.denominator%p,p)
    assert int(fP(12))%p==0 and int(fP.derivative()(12))%p
    l,k=C.evaluator(['l','k'],red)({'d':flint.nmod(12,p)})
    assert (int(l),int(k),int(l*l-4*k))==(13,45,90) and pow(90,50,101)==100
    print('D=0 is inconsistent; E=0 forces a zero left node. Remaining P irreducible of degree 12.')
    print('At p=101, d=12, z has polynomial z^2+13z+45 of nonsquare discriminant 90.')
    print('Nine original middle equations vanish identically in K24.')
if __name__=='__main__':main()
