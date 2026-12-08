"""Exact checks (sympy) of the formulas used in verify.cpp and of the bounds in NOTES.md. Run: python3 identities.py"""
import sympy as sp
R=sp.Rational; w,t,S,P,x1,x2,x3,e,g,mu,nu,s=sp.symbols('w t S P x1 x2 x3 e g mu nu s')
I=lambda f: sp.integrate(sp.expand(f),(t,0,1))
# nodes: int t pi = int t^2 pi = 0, pi = (t^2-St+P)(1-wt)
D=3*w**2-12*w+10; sol=sp.solve([I(t**k*(t**2-S*t+P)*(1-w*t)) for k in (1,2)],[S,P]); A=4*w**2-15*w+12; B=6*w**2-20*w+15
assert sp.cancel(sol[S]-A/D)==0 and sp.cancel(sol[P]-B/(5*D))==0
assert sp.cancel(sol[S]**2-4*sol[P]-(8*w**4-72*w**3+225*w**2-280*w+120)/(5*D**2))==0
assert sp.cancel(R(1,4)-sol[S]/3+sol[P]/2-w**2/(60*D))==0
# x1 = 2P/(S+sqrt(S^2-4P)) = (2/5)B/(A+r), r = D(x2-x1)
for p in (D,A,B): assert sp.Poly(p,w).count_roots(R(52,100),R(11271,10000))==0 and p.subs(w,1)>0
# weights: b_i x_i prod(x_i-x_k) = J_jk if the formula is exact for t(t-x_j)(t-x_k)
J=lambda a,b: I(t*(t-a)*(t-b)); assert sp.expand(J(x1,x2)-(R(1,4)-(x1+x2)/3+x1*x2/2))==0
# beta_i y_i on R is (Y/..) times the divided difference: -(nu-mu), nu-e, -(mu-e) on e, mu, nu annihilates 1 and c
q=[-(nu-mu),nu-e,-(mu-e)]; assert sp.expand(sum(q))==0 and sp.expand(q[0]*e+q[1]*mu+q[2]*nu)==0
# row f uses stage 2 only: a = e^2/(2g); y, u, v and theta = u/y
a=e**2/(2*g); y=-a*g**2/2; u=a*g**2-e**3/3; assert sp.simplify(y+e**2*g/4)==0 and sp.simplify(u/y-(4*e/(3*g)-2))==0 and sp.simplify(a*g**3-e**4/4-e**2/2*(g**2-e**2/2))==0
# row p uses f only, e = 2p/3: v_1 = -x1^4/36
assert sp.simplify(x1**2/(2*(2*x1/3))*(2*x1/3)**3-x1**4/4+x1**4/36)==0
# patterns II: mu/eps <= (3/2) max of n_o/eps = s+(s-2/3)(2/(1+2(s-1)^2)-1), s = g/eps in [1,3/2];  < 1.7839, so mu/eps < 2.6759
N=sp.Poly(sp.expand((R(17839,10000)-s)*(1+2*(s-1)**2)-(s-R(2,3))*(1-2*(s-1)**2)),s); assert N.count_roots(1,R(3,2))==0 and N.eval(1)>0 and R(3,2)*R(17839,10000)<R(2676,1000)
print('all identities hold')
