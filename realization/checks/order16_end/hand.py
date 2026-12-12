"""hand.py   Exact checks (sympy, over Q) of the identities used in CHECK.md, and the ratio c_6/c_5 in the stored methods of orders 20 to 23."""
from sympy import *
from dims import load, mp
t,s,k,y,j,d,e,x=symbols('t s k y j d e x'); J=lambda f:integrate(expand(f).subs(t,s),(s,0,t))
I01=lambda f:integrate(expand(f),(t,0,1))
for i in range(1,8): assert expand(J(J(t**i))-t*J(t**i)+J(t*t**i))==0
print('J^2-tJ+Jt = 0 on t..t^7')
a=symbols('a0:7'); L=sum(a[i]*t**i for i in range(7))+t**7; S=solve([I01(t*(1-t)*L*t**i) for i in range(7)],a); L=L.subs(S); L=expand(L/L.subs(t,1)); K=expand(t*L)
print('K =',K,'  <K> =',I01(K),'  <t^a K> equal for a = 0..7:',len({I01(t**i*K) for i in range(8)})==1,'  L(0) =',L.subs(t,0)); assert I01(K)==Rational(1,72)
# stage 6: N_6 = f'(1)+(1/c_6-1)f'(0); values on t..t^4
N6=lambda f,c:diff(f,t).subs(t,1)+(1/c-1)*diff(f,t).subs(t,0)
g,h=symbols('g h')
r=[simplify(N6(expand(t**(i+1)-x*t**i),x)-(7-6*x)-(-12*(1-x))/(i+1)) for i in (1,2,3)]; print('stage 6: N_6((t-c_6)f) = (7-6c_6) f(1) - 12(1-c_6) int_0^1 f on t,t^2,t^3:',r); assert not any(r)
# opening II: N_7 = f(k)-a f(1)
aa=k**3*(6*k**2-15*k+10); N7=lambda f:f.subs(t,k)-aa*f.subs(t,1)
A,B=symbols('A B'); eq=[expand(N7(J(t**i))-A-B*N6(t**i,k)) for i in (1,2,3,4)]; so=solve(eq[2:],[A,B]); print('opening II: N_7(Jf) = A f(1) + B N_6(f), B =',factor(so[B]),' residuals',[simplify(q.subs(so)) for q in eq])
q=t*(t-1)*(t-Rational(1,2))*(t-k); print('opening II: q killed by f(1), N_6, N_7:',[simplify(z) for z in (q.subs(t,1),N6(q,k),N7(q))]); q1=t**2*(t-1)**2; print('opening I: q killed by f(1), f\'(1), f\'(0):',[z for z in (q1.subs(t,1),diff(q1,t).subs(t,1),diff(q1,t).subs(t,0))])
# Lemma 3, last step: N_7(t^j) proportional to y^j/((j+1)(j+2))
print('opening I: j(j+1)(j+2), j = 2..5:',[n*(n+1)*(n+2) for n in range(2,6)],' 60^2-24*120 =',60**2-24*120)
P=expand(y**2*(j+1)*(j+2)-(1+k)*y*(j+1)*(j+4)+k*(j+3)*(j+4)); G=groebner([Poly(P,j).coeff_monomial(j**i) for i in range(3)],y,k,order='lex'); print('opening II: coefficients in j all 0 gives the ideal',G.exprs,'so k = 0')
R='../../../'
for f in ('search/solutions/s47_p20_cgpt.txt','search/solutions/s52_p21_cgpt.txt','search/solutions/s56_p22_cgpt.txt','search/solutions/s60_p23_cgpt.txt'):
    M,b,n=load(R+f); c=[1-mp.fsum(M[n-1-i]) for i in range(n)]; z=c[5]/c[4]; print(f,'right end: c_6/c_5 =',mp.nstr(z,12),' 216z^5-738z^4+723z^3+72z^2-346z+48 =',mp.nstr(216*z**5-738*z**4+723*z**3+72*z**2-346*z+48,3))
