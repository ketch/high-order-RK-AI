"""Normalized quintics at the endpoint of A1, physical coordinate t/k."""
import itertools as it
import sympy as S
from endpoint_opening import b,t,k,eligible
from endpoint_pair import shape
from beta_norm import call

z=S.symbols('z')
def alpha_I():
    f=sum(v*t**i for i,v in enumerate(shape(1,5,b)))
    h=S.Poly(S.cancel((t*f-2*S.integrate(f,t))/t**3),t)
    A,B,C,D=h.all_coeffs()
    g=15*(A*C+A*B*t+A*A*t*t)-4*(B+A*t)**2
    return eligible(S.resultant(h.as_expr(),g,t),1)

def primitive(e):
    return S.Poly(e,b,k,z,domain=S.QQ).clear_denoms(convert=True)[1].primitive()[1].as_expr()

def beta_I():
    f=sum(v*t**i for i,v in enumerate(shape(1,5,b)))
    j=S.integrate(f,t)
    base=eligible(S.resultant(S.cancel(f/t),S.cancel(j/t**2),t),1)
    P0=S.cancel(j.subs(t,k)*(f+t*f.diff(t)).subs(t,k)-k*f.subs(t,k)**2)
    factors=S.factor_list(P0)[1]
    root_polys=base[:]
    for v,e in factors:
        if not v.has(k): root_polys+=eligible(v,1)
    W,=[v for v,e in factors if v.has(k) and v!=k]
    L=S.cancel((j.subs(t,k)*t*f - k*f.subs(t,k)*j)/t**2)
    H=S.cancel((L.subs(t,z)-L.subs(t,k)-(z-k)*L.diff(t).subs(t,k))/(z-k)**2)
    dual=[0,1]; deriv=[0,0]
    for i in range(1,6):
        dual.append(dual[-1]*z)
        deriv.append(deriv[-1]*z+i*k**(i-1)-(f.diff(t).subs(t,k) if i==1 else 0))
    q=t*t*(t-k)**2
    def pair(v,n):return sum(co*n[j[0]] for j,co in S.Poly(v,t).terms())
    mat=[(pair(v,dual),pair(v,deriv)) for v in (f,j,S.integrate(S.integrate(q,t),t))]
    E=[primitive(a*d-bb*c) for (a,bb),(c,d) in it.combinations(mat,2)]
    P,H=primitive(W),primitive(H)
    for a in E:
        counts,g,d=call(P,H,a,small=True)
        if g is None:continue
        extra=eligible(g.as_expr(),1)
        root_polys+=extra+[b-(i-5) for i,v in enumerate(counts) if v]
        print('[X] I-beta F2 first norm residual shape degrees',[S.degree(v,b) for v in extra],flush=True)
        return list(dict.fromkeys(root_polys))
    raise ValueError('norm identically zero')

def alpha_II():
    f=sum(v*t**i for i,v in enumerate(shape(1,5,b)))
    j=S.integrate(f,t)
    a=z**3*(6*z**2-15*z+10)
    E=S.cancel((f.subs(t,k*z)-a*f.subs(t,k))/(k*z*(z-1)))
    poles=S.factor_list(S.resultant(E,E.diff(k),z))[1]
    roots=[];W=[]
    for v,e in poles:
        if v==k:continue
        if v.has(k):W.append(v)
        else:roots.extend(eligible(v,1))
    assert len(W)==1
    h=S.integrate(t*(t-k)*(t-k/2)*(t-z*k),t)
    cols=[S.Poly(v,t) for v in (h,t*h,t*f,j)]
    M=S.Matrix([[v.nth(i) for v in cols] for i in range(2,7)])
    common=None
    for ix in ((0,1,2,3),(0,1,2,4)):
        minor=primitive(M[list(ix),:].to_DM().det().as_expr())
        counts,g,d=call(primitive(W[0]),primitive(E),minor,small=True)
        if common is None: common=g; mult=counts
        else:common=common.gcd(g); mult=list(map(min,mult,counts))
    roots.extend(eligible(common.as_expr(),1))
    roots.extend(b-(i-5) for i,n in enumerate(mult) if n)
    return list(dict.fromkeys(roots))
