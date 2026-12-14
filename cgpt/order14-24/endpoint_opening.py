"""A1 with central nodes 0,k. Isolate shapes using roots of the opening quintic."""
import itertools as it
from math import factorial
from fractions import Fraction as F
import sympy as S
from endpoint_pair import shape

b,t,k=S.symbols('b t k')
def primitive(v):
    return S.Poly(v,b,domain=S.QQ).clear_denoms(convert=True)[1].primitive()[1].as_expr()

def shapes(m,radial):
    v=shape(m,5,b)
    h=[(i-m)*a if radial else a for i,a in enumerate(v)]
    poly=S.Poly(sum(a*t**i for i,a in enumerate(h)),t)
    # I-beta requires a nonzero double root. II-beta requires roots c,c/2.
    # II-alpha requires this same root ratio for the derivative of h.
    forms=[]
    for mode in ('double','ratio','derivative'):
        H=poly.diff() if mode=='derivative' else poly
        H=S.exquo(H.as_expr(),t**min(i[0] for i in H.monoms()))
        rhs=S.diff(H,t) if mode=='double' else H.subs(t,2*t)
        a=S.resultant(H,rhs,t)
        assert a!=0
        factors=[f for f,n in S.factor_list(a)[1] if S.rem(S.sympify(v[5]),f,b)!=0]
        forms.extend(factors)
        print('  shape',m,'radial',radial,mode,[(S.degree(f,b),str(f))for f in factors],flush=True)
    return list(dict.fromkeys(forms))

def coefficients(m):
    # Multiply all f_i by k^5. The central nodes have physical values 0,k.
    return [a*k**(5-i) if a else 0 for i,a in enumerate(shape(m,5,b))]

def middle_row(f,a,d):
    return [sum(z*F(factorial(i)*factorial(i+a+d)*factorial(j),factorial(i+d)*factorial(i+j+a+d+1))
                for i,z in enumerate(f) if z) for j in range(1,6)]

def curve(m):
    f=coefficients(m)
    rows=[middle_row(f,a,d) for a,d in [(0,1),(1,1),(0,2),(1,2),(0,3)]]
    v=S.Matrix(rows).to_DM().det().as_expr()
    fs=[q for q,n in S.factor_list(v)[1] if q.has(b) and q.has(k)]
    assert len(fs)==1
    assert S.degree(fs[0],k)==(10 if m==1 else 5) and not S.Poly(fs[0],k).LC().has(b)
    for q,n in S.factor_list(v)[1]:
        assert q==fs[0] or q==k or (not q.has(k) and S.rem(shape(m,5,b)[5],q,b)==0)
    return fs[0]

def derivative_double(m):
    h=S.diff(sum(a*t**i for i,a in enumerate(shape(m,5,b))),t)
    h=S.cancel(h/t**(m-1))
    v=S.resultant(h,h.diff(t),t)
    return eligible(v,m)

def eligible(v,m):
    assert v
    return [q for q,n in S.factor_list(v)[1] if S.rem(shape(m,5,b)[5],q,b)!=0]

def beta_f4(m,derivative_shift=0):
    # For V=<f,t f'>, h has roots c,c/2; N7 annihilates V.
    y=S.symbols('y')
    f=sum(a*t**i for i,a in enumerate(shape(m,5,b)))
    v=(t-derivative_shift)*f.diff(t)
    h=f.subs(t,t/2)*v-f*v.subs(t,t/2)
    E=S.cancel((f.subs(t,y*t)-y**3*(6*y*y-15*y+10)*f)/(t**m*y**m*(y-1)))
    order=m if not derivative_shift else m-1
    E2=S.cancel((v.subs(t,y*t)-y**3*(6*y*y-15*y+10)*v)/(t**order*y**order*(y-1)))
    D=S.resultant(E,E2,y)
    assert D
    def split(P):
        param=[]; other=[]
        for g,e in S.factor_list(P)[1]:
            if g==t:continue
            if g.has(t):other.append(g)
            elif g.has(b):param.extend(eligible(g,m))
        return param,other
    a,H=split(h);a1,R=split(D)
    roots=a+a1
    for u in H:
        for v in R:
            roots.extend(eligible(S.resultant(u,v,t),m))
    return list(dict.fromkeys(roots))

def valuation_two_restriction():
    from implicit import parametrization,x
    n=[0,0]+[v.as_expr() for v in parametrization('Ib')]
    M=S.Matrix([[j for j in range(2,6)],n[2:6],[n[j+1]/(j+1) for j in range(2,6)]])
    g=S.Poly(S.gcd_list([M[:,list(ix)].det() for ix in it.combinations(range(4),3)]),x).monic()
    assert S.factor(g.as_expr())==x**2*(x-1)**2
    assert n[2].subs(x,0)!=0 and all(n[j].subs(x,0)==0 for j in range(3,7))
    assert all(2*n[j].subs(x,1)==j*(j-1)*n[2].subs(x,1) for j in range(2,7))
    print('[X] I-beta two-dimensional higher-valuation tail: minor gcd',S.factor(g.as_expr()),flush=True)
