"""Facts about the quadrature formula on 0 < w <= 1.1271 (w = 1/x3), exact (sympy, Sturm sequences)."""
import sympy as sp
w,t,a,b=sp.symbols('w t a b'); R=sp.Rational; W1=R(11271,10000)
# nodes: int t pi = int t^2 pi = 0, pi=(t^2-S t+P)(t-1/w); multiply by w
S,P=sp.symbols('S P'); pi=(t**2-S*t+P)*(w*t-1)
sol=sp.solve([sp.integrate(sp.expand(t*pi),(t,0,1)),sp.integrate(sp.expand(t**2*pi),(t,0,1))],[S,P],dict=True)[0]
D=3*w**2-12*w+10; A=4*w**2-15*w+12; B=6*w**2-20*w+15
print('S=A/D, P=B/(5D):',sp.simplify(sol[S]-A/D)==0,sp.simplify(sol[P]-B/(5*D))==0)
def positive(p,lo,hi,name):
    p=sp.Poly(sp.expand(p),w); n=p.count_roots(lo,hi); s=p.eval((lo+hi)/2); print('%-62s'%name,'zeros in [%s,%s]: %d, sign %s'%(lo,hi,n,'+' if s>0 else '-')); assert n==0 and s>0
positive(D,0,W1,'D > 0'); positive(A,0,W1,'A > 0 (x1+x2 > 0)'); positive(B,0,W1,'B > 0 (x1 x2 > 0)')
positive(5*A**2-4*B*D,0,W1,'discriminant > 0 (x1, x2 real and different)')
positive(180*A**2-169*B*D,0,W1,'x2 > 9 x1/4:  (x1+x2)^2/(x1 x2) > (13/4)^2/(9/4)')
# x3 > x2, i.e. 1 - w S + w^2 P > 0 and w S < 2
positive(5*D-5*w*A+w**2*B,0,W1,'(x3-x1)(x3-x2) > 0'); positive(2*D-w*A,0,W1,'x1+x2 < 2 x3')
# w x2 < 4/9 for w <= 0.5201: (4/9)^2 - (4/9) w S + w^2 P > 0 and w S < 8/9
c=R(4,9); W0=R(5201,10000)
positive(5*D*c**2-5*c*w*A+w**2*B,0,W0,'(4/9 - w x1)(4/9 - w x2) > 0'); positive(8*D-9*w*A,0,W0,'w(x1+x2) < 8/9')
# w <= 10/(5+sqrt15) < 1.12703
print('10/(5+sqrt15) < 1.12703:',bool((R(10)/R(112703,100000)-5)**2<15))
# signs of J12, J13, J23 (b_i > 0): J12 = w^2/(60D); J13 J23 < 0 as a function of w, and J23 > 0 > J13 by one sample
J=lambda x,y:R(1,4)-(x+y)/3+x*y/2
print('J12 = w^2/(60 D):',sp.simplify(R(1,4)-A/D/3+B/(5*D)/2-w**2/(60*D))==0)
x3=1/w; u=R(1,4)-x3/3; v=-R(1,3)+x3/2   # J(x,x3)=u+v x
pr=sp.together(u**2+u*v*A/D+v**2*B/(5*D)); pr=sp.cancel(pr*w**2*D); positive(-pr,R(1,2),W1,'J13 J23 < 0')
# n_o bound of patterns II: h(t) = t+(t-2/3)(2/(1+2(t-1)^2)-1) < 1.784 on [1,3/2]
h=sp.together(R(1784,1000)-(w+(w-R(2,3))*(2/(1+2*(w-1)**2)-1))); positive(sp.numer(h)*sp.sign(sp.denom(h).subs(w,1)),1,R(3,2),'patterns II: n_o/eps < 1.784')
s=R(8,10); xs=[sp.N(z) for z in sp.roots(t**2-(A/D).subs(w,s)*t+(B/(5*D)).subs(w,s),t)]; xs.sort(); print('sample w=0.8: x1,x2 =',xs,' J23 %.5f J13 %.5f'%(J(xs[1],1/s),J(xs[0],1/s)))
