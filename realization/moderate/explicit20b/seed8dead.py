"""NOTES.md, Section 3: seed of order 8, K = 8, six stages of orders 6, 7, 8, 8, 8, 8 before the marks. Exact check of the relation J(t(t-1)f) in <J^2((2t-1)f), J^3 f>, f spanning U(5)."""
from sympy import *
t=symbols('t'); c=symbols('c0:6'); J=lambda p: integrate(expand(p),(t,0,t))
p=sum(c[i]*t**i for i in range(6)); s=solve([p.subs(t,0),p.subs(t,1)]+[integrate(p*t**i,(t,0,1)) for i in range(3)],c[:5],dict=True)[0]; f=factor(p.subs(s).subs(c[5],1)); print("f =",f)
L=[J(f),J(t*f),J(t**2*f),J(J(f)),J(J(t*f)),J(J(J(f)))]; M=Matrix([[Poly(q,t).coeff_monomial(t**k) for k in range(9)] for q in L]); print("rank of Jf, Jtf, Jt^2f, J^2f, J^2tf, J^3f:",M.rank())
x,y=symbols('x y'); print("J(t(t-1)f) = x J^2((2t-1)f) + y J^3 f:",solve(Poly(expand(J(t*(t-1)*f)-x*J(J((2*t-1)*f))-y*J(J(J(f)))),t).coeffs(),[x,y]))
