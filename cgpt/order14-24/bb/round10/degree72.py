"""One-variable content proof independent of the mixed factorization."""
import sympy as S
from functools import reduce
a,d=S.symbols('a d')
def prim(v):
    w=[S.Poly(y,a,d,domain=S.QQ)for y in v]
    g=reduce(S.Poly.gcd,w)
    return [y.exquo(g).as_expr()for y in w]
def high(tag):
    if tag=='IIa':return prim([j*(a**(j-1)-a**3*(6*a*a-15*a+10))for j in range(2,7)])
    P=[1];W=[0]
    for j in range(2,6):P.append(a*P[-1]);W.append(a*W[-1]+j)
    f=lambda v:2*v[4]-6*v[3]+5*v[2]
    return prim([x*f(W)-y*f(P)for x,y in zip(P,W)])
def rows(tag):
    n=[0,0]+high(tag)
    M=S.Matrix([[j*((j-1)*d*n[j-2]-(j+1)*n[j-1]),j*d*n[j-1]-(j+1)*n[j],-n[j],
                 (j+1)*((j+2)*n[j]-j*d*n[j-1])]for j in range(4,7)])
    t,s,b,u=prim([(-1)**j*M[:,[i for i in range(4)if i!=j]].det()for j in range(4)])
    for j in [3,2]:
        n=prim([0]*(j-2)+[j*((j+1)*(d*u+t)-d*s)*n[j-1]+(b-(j+1)*((j+2)*u-s))*n[j]]+
              [j*(j-1)*d*t*x for x in n[j-1:]])
    # theta equation and row one after substituting theta=n[0] only outside M_0
    A=[0,54,-675,3300,-7425,7722,-3003,0]
    g=[0]+[54*A[i]+(i+1)*A[i+1]for i in range(1,7)]
    P=prim([-n[0]]+[A[i]*n[i]for i in range(1,7)])
    Q=prim([((s-2*u)*d-2*t)*n[0]+((6*u-2*s)-b)*n[1]]+
           [d*(t*g[j-1]*n[j-1]-u*j*A[j]*n[j])for j in range(1,7)]+[d*t*g[6]*n[6]])
    return P,Q
def run(tag):
    P,Q=rows(tag)
    f=lambda v:max(S.degree(t,d)for t in v)
    m,h=f(P),f(Q);N=h*(len(P)-1)+m*(len(Q)-1)
    assert tag in ("Ib","IIa")
    def one(v):
        c=S.Symbol('c')
        return S.Poly(sum(z*c**i for i,z in enumerate(v)),c,d,a,domain=S.QQ).clear_denoms(convert=True)[1]
    assert m==6 and h==9 and N==96
    for v in [P,Q]:
        t=one(v).terms()
        print(len(t))
        for e,w in t:print(*e,w)
if __name__=='__main__':
 import sys
 run(sys.argv[1])
