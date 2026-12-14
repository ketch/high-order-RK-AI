"""Validate the polynomial sizes and the coefficient bound for crt.cpp."""
from math import gcd
import sys,hashlib
import sympy as S
def verify(filename):
    x=iter(map(int,open(filename).read().split()))
    scales=[28800]*4+[8640]*13+[120]*6+[1]*7
    v=[]
    for i,m in enumerate(scales):
        t=[(next(x),next(x),next(x)*m,next(x)) for _ in range(next(x))]
        assert all(d and a%d==0 for k,j,a,d in t)
        if i>=23:assert gcd(*(a//d for k,j,a,d in t))==1
        v.append(sum(abs(a//d) for k,j,a,d in t))
    # Coefficients from the inverse pairing, also used in exact.cpp.
    I=S.Matrix(6,6,lambda i,j:S.Rational(next(x),next(x)))
    assert I*S.Matrix(6,6,lambda i,j:S.factorial(i+1)*S.factorial(j+1)/S.factorial(i+j+4))==S.eye(6)
    assert list(x)==[]
    b=I.row(0)/56
    a=S.Matrix([[S.Rational(1,(i+2)*(i+3)) for i in range(6)]])*I
    g=S.Matrix([[S.Rational(1,i+2) for i in range(6)]])*I-b
    assert list(a)==[54,-675,3300,-7425,7722,-3003]
    assert list(b)==[-54,1350,-9900,29700,-38610,18018]
    assert list(g)==[1566,-26550,148500,-362340,398970,-162162]
    E,t,s,be,u=(sum(v[i:j]) for i,j in [(0,4),(4,7),(7,10),(10,14),(14,17)])
    n=v[17:23]
    N0=2*(3*(u+t)+s)*n[0]+(be+12*u+3*s)*n[1]
    N=[2*t*i for i in n]
    norm=lambda w:sum(abs(i)*j for i,j in zip(w,N))
    P=N0+norm(a)
    Q=(s+2*u+2*t)*N0+(2*s+6*u+be)*N[0]+u*norm(b)+t*norm(g)
    height=(int(P)**7*int(Q)**6)**3*E**57*2**744
    print("bits E P Q bound",*[int(t).bit_length() for t in [E,P,Q,height]])
    assert 2*height<2**4800
    print("input sha256",hashlib.sha256(open(filename,"rb").read()).hexdigest())
if __name__=='__main__':
    verify(sys.argv[1])

