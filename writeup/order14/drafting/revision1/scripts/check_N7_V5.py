import sympy as sp
t,c6,c7,k=sp.symbols('t c6 c7 kappa')
a,b,n75=sp.symbols('a b n75')
def mk(N7_V4, c7v):
    # N7 on V5: linear, N7(t^j) for j<=4 from formula, N7(t^5)=n75
    def N7(f):
        f=sp.Poly(sp.expand(f),t)
        s=0
        for (j,),co in f.terms():
            s+= co*(n75 if j==5 else N7_V4(t**j))
        return sp.expand(s)
    return N7
N5=lambda f: f.subs(t,1)
def check(N7_V4,N6,c7v,label,expect):
    N7=mk(N7_V4,c7v)
    eqs=[sp.expand(N7((t-c7v)*t**j)-a*N5(t**j)-b*N6(t**j)) for j in range(1,5)]
    sol=sp.solve(eqs,[a,b,n75],dict=True)
    print(label, [ {kk:sp.factor(v) for kk,v in s.items()} for s in sol], 'expected', sp.factor(expect))
# opening I
N6I=lambda f: sp.diff(f,t).subs(t,1)+(1/c6-1)*sp.diff(f,t).subs(t,0)
N7I=lambda f: sp.diff(f,t).subs(t,1)-(1/c6-1)*(1/c7-1)*sp.diff(f,t).subs(t,0)
check(N7I,N6I,c7,'I',5)
# opening II: c6=c7=kappa
Ups=k**3*(6*k**2-15*k+10)
N6II=lambda f: sp.diff(f,t).subs(t,1)+(1/k-1)*sp.diff(f,t).subs(t,0)
N7II=lambda f: f.subs(t,k)-Ups*f.subs(t,1)
check(N7II,N6II,k,'II',k**5-Ups)
