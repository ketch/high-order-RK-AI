"""(B1), exact inequalities, own derivation. Run: python3 b1_exact.py"""
from sympy import *
l,s,M,t=symbols('l s M t'); q=Rational
# q = s p, e = 2p/3 (p = 1): two-point row with mean 2s/3 on the nodes 2/3, 1
E=2*s/3; Var=(1-E)*(E-q(2,3)); assert expand(18*(Var-s**2/18)-(20*s-12-9*s**2))==0 and discriminant(20*s-12-9*s**2,s)<0
# r: (9/4-M)(M-1) > M^2/8, M = r/p
assert expand(8*((q(9,4)-M)*(M-1)-M**2/8)+(9*M**2-26*M+18))==0; Mm=max(solve(9*M**2-26*M+18,M)); assert Mm<q(17385,10000)
rho=(6-sqrt(6))/10; bound=((Mm-1)*rho/2)**2; assert bound<q(172,10000)
m=[integrate(expand(t**(k+1)*(l-t)**2),(t,0,1)) for k in range(3)]; f=Poly(expand(m[2]*m[0]-m[1]**2-q(172,10000)*m[0]**2),l); assert f.degree()==4 and f.count_roots()==0 and f.LC()>0 and Poly(m[0],l).count_roots()==0
assert q(9,4)*rho<q(4,5)<(5+sqrt(15))/10
print('B1: all inequalities exact; bound for the variance on [p, 1.7385p]:',N(bound,6),'  smallest variance of t(l-t)^2 on [0,1]:',min(N((m[2]/m[0]-(m[1]/m[0])**2).subs(l,r),6) for r in real_roots(Poly(numer(together(diff(m[2]/m[0]-(m[1]/m[0])**2,l))),l))))
