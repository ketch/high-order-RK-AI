"""One-parameter inequalities of Lemma 6, exact. The nodes x1 < x2 < x3 of the formula with three nodes form a curve: x1+x2 = S(x3), x1 x2 = P(x3).
F(x1,x2,x3) has no zero on the curve if the norm F(x1,x2,x3) F(x2,x1,x3), a rational function of w = 1/x3, has none for 0 < w <= 11271/10000
(Sturm sequences). The curve is connected (discriminant S^2-4P > 0), so one sample gives the sign of F. Run: python3 lemma6_sturm.py"""
import sympy as sp
from sympy import Rational as R
x1,x2,x3,w,S,P,t=sp.symbols('x1 x2 x3 w S P t')
I=lambda f: sp.integrate(sp.expand(f),(t,0,1))
sol=sp.solve([I(t*(t**2-S*t+P)*(1-w*t)),I(t**2*(t**2-S*t+P)*(1-w*t))],[S,P],dict=True)[0]; Sw,Pw=sp.factor(sol[S]),sp.factor(sol[P])
print('S =',Sw,'  P =',Pw)
W=R(11271,10000); assert (10/W-5)**2<15 and 10/W>5          # W > 10/(5+sqrt 15)
def noroot(f,name):
    n,d=sp.fraction(sp.cancel(sp.together(f)))
    for q in (n,d):
        q=sp.Poly(q,w)
        while q.eval(0)==0: q=sp.Poly(sp.cancel(q.as_expr()/w),w)
        assert q.count_roots(0,W)==0,(name,q)
disc=sp.cancel(Sw**2-4*Pw); noroot(disc,'disc'); assert disc.subs(w,1)>0; noroot(Pw,'P'); noroot(Sw,'S'); assert Pw.subs(w,1)>0 and Sw.subs(w,1)>0   # 0 < x1 < x2
b1=sp.cancel(I((t**2-Sw*t+Pw)*(1-w*t))); print('sign of b_1: int pi(t)/(-x3) at w=1:',b1.subs(w,1))
def red(F):
    """norm of F over the exchange x1 <-> x2"""
    F=sp.Poly(sp.expand(F.subs(x1,S-x2)),x2); r=sp.rem(F,sp.Poly(x2**2-S*x2+P,x2),x2); B,A=r.coeff_monomial(x2),r.coeff_monomial(1)
    N=A**2+A*B*S+B**2*P; return sp.cancel(sp.together(N.subs({S:Sw,P:Pw,x3:1/w})))
def val(F,w0):
    """F at the point w0 of the curve, and its conjugate, 60 digits"""
    s,p=Sw.subs(w,w0),Pw.subs(w,w0); d=sp.sqrt(s*s-4*p); return [sp.N(F.subs({x1:a,x2:b_,x3:1/w0,w:w0}),60) for a,b_ in (((s-d)/2,(s+d)/2),((s+d)/2,(s-d)/2))]
def positive(name,F,conj=False):
    """conj: the norm may have zeros; at each of them the conjugate must vanish and F must not"""
    if conj:
        n,d=sp.fraction(red(F)); assert sp.Poly(d,w).count_roots(R(1,10**6),W)==0; n=sp.Poly(n,w); assert n.eval(0)!=0; roots=[r for r in n.real_roots() if 0<sp.N(r,30)<=W]
        assert roots
        for r in roots: a,b_=val(F,sp.N(r,80)); assert abs(b_)<sp.Float('1e-35') and a>sp.Float('1e-6'),(a,b_); print('    zero of the conjugate at w = %s, F = %s there'%(sp.N(r,6),sp.N(a,4)))
    else: noroot(red(F),name)
    w0=R(1); s,p=Sw.subs(w,w0),Pw.subs(w,w0); d=sp.sqrt(s*s-4*p); v=F.subs({x1:(s-d)/2,x2:(s+d)/2,x3:1/w0,w:w0}); assert sp.N(v,40)>0,(name,sp.N(v)); print('%-40s > 0 on the whole curve'%name)
J=lambda a,b: R(1,4)-(a+b)/3+a*b/2
m2,m3=2*x2/3,2*x3/3; D=x1**3*J(x2,x3)
positive('x3-x2',x3-x2)
positive('x1-1/10',x1-R(1,10)); positive('0.3551-x1',R(3551,10000)-x1)
positive('J23',J(x2,x3)); positive('-J13',-J(x1,x3)); positive('J12',J(x1,x2)); positive('x2-9x1/4',x2-R(9,4)*x1)
positive('(i)  K3-(x2-m3)m3, times 18 x3 J12', x3*J(x1,x2)*(x3**2-18*(x2-m3)*m3)-D)
positive('(ii) (x3-m2)(m2-4x1/3)-K2, scaled', -x2*J(x1,x3)*(18*(x3-m2)*(m2-R(4,3)*x1)-x2**2)-D)
positive('mu < x2: (x2/3)(m2-x1)-K2, scaled', -x2*J(x1,x3)*(18*(x2-m2)*(m2-x1)-x2**2)-D)
# patterns II with nu before x2: nu <= (3/2)2.676 eps, eps <= 2x1/3, so V3 <= (4.014(2x1/3)-m3)(m3-2x1/3); this is < K3
positive('II, nu before x2: K3 - bound, scaled', x3**3*J(x1,x2)-D-18*x3*J(x1,x2)*(R(2676,1000)*x1-m3)*(m3-2*x1/3),conj=True)
assert R(62,100)*R(2,3)*R(887,1000)>R(2,3)*R(3551,10000)                # 2x1/3 < 0.62 m3: the bound increases with eps
# x1 and x2 decrease with w: x' = (S'x-P')/(2x-S), and 2x-S = -(x2-x1) at x1, x2-x1 at x2. Used in pattern2.cpp
d=sp.Poly(3*w**2-12*w+10,w); assert sp.cancel(R(1,6)-Sw/5+Pw/4-1/(60*d.as_expr()))==0 and d.count_roots(0,W)==0
S1,P1=sp.cancel(sp.diff(Sw,w)),sp.cancel(sp.diff(Pw,w)); positive('-dx1/dw',S1*x1-P1); positive('-dx2/dw',-(S1*x2-P1))
# (iii) x2 < nu < x3: nu >= m3+max(K3,0)/(m3-eps) and nu <= m2+K2/(m2-max(2eps,x1)). For eps in [lo x1, hi x1]: the first bound is
# >= m3+K3/(m3-lo x1), the second <= m2+K2/(m2-max(2hi,1) x1). All is multiplied by the positive denominators of K3, K2 and of these fractions.
j12,j13,j23=J(x1,x2),-J(x1,x3),J(x2,x3); k3=x3**3*j12-D; d3=18*x3*j12; k2=x2**3*j13+D; d2=18*x2*j13      # K3 = k3/d3, K2 = k2/d2
for lo,hi in ((R(0),R(1,2)),(R(1,2),R(7,12)),(R(7,12),R(2,3))):
    f3,f2=m3-lo*x1,m2-max(2*hi,1)*x1; positive('(iii) eps/x1 in [%s,%s]: f2'%(lo,hi),f2)
    positive('(iii) eps/x1 in [%s,%s]'%(lo,hi),(m3-m2)*d3*f3*d2*f2+k3*d2*f2-k2*d3*f3)
# control: a false inequality must be rejected
try: positive('control x2-3x1',x2-3*x1); raise SystemExit('control failed')
except AssertionError: print('control: x2 > 3 x1 is rejected, as it should be')
