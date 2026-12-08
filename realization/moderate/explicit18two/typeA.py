# typeA.py: left end T' over the opening II alpha F4 (type A): k with a common zero x1 != 0 of J^2 v0 and J^3 v0.  Exact resultant (sympy).
import sympy as sp
t,k=sp.symbols('t k')
J=lambda f: sp.integrate(sp.expand(f),(t,0,t))
p3=t*(t-1)*(t-sp.Rational(1,2)); u4=sp.expand((t-k)*p3); h=J(u4)
e=(72*k**3-108*k**2+12*k+12)/(6*k**4-10*k**3+3*k**2)
hp=sp.Poly(h,t); v0=t+sum(e*hp.coeff_monomial(t**j)/(j-1)*t**j for j in range(2,6))
# check: nu7 = delta_k - a delta_1 kills h and v0
a=k**3*(6*k**2-15*k+10)
print('nu7(h)',sp.simplify(h.subs(t,k)-a*h.subs(t,1)),' nu7(v0)',sp.factor(sp.together(v0.subs(t,k)-a*v0.subs(t,1))))
H=J(J(v0)); G=J(H); A=sp.numer(sp.together(sp.expand(H/t**3))); B=sp.numer(sp.together(sp.expand(G/t**4)))
R=sp.factor(sp.resultant(sp.Poly(A,t),sp.Poly(B,t),t)); print(R)
for f,m in sp.factor_list(R)[1]:
    if sp.degree(f,k)>0:
        for r in sp.Poly(f,k).nroots(n=20,maxsteps=500):
            if abs(sp.im(r))<1e-15:
                r=sp.re(r)
                try:
                    za=sp.Poly(A.subs(k,r),t).nroots(n=15,maxsteps=500); zb=sp.Poly(B.subs(k,r),t).nroots(n=15,maxsteps=500)
                except Exception as ex: print('k',r,ex); continue
                x8=sp.Poly(sp.expand(v0.subs(k,r)*h.subs(k,r).subs(t,1)-h.subs(k,r)*v0.subs(k,r).subs(t,1)),t).nroots(n=12,maxsteps=500)
                print('k',sp.N(r,12),'zeros H',[sp.N(z,7) for z in za],'zeros JH',[sp.N(z,7) for z in zb],'x8',[sp.N(z,7) for z in x8])
