import sympy as sp
t,s=sp.symbols('t s')
def J(p): return sp.integrate(p,(t,0,t))
def B(f,g):
    f=sp.sympify(f); g=sp.sympify(g); return sp.integrate(sp.expand(f*g.subs(t,1-t)),(t,0,1))
K=t-27*t**2+225*t**3-825*t**4+1485*t**5-1287*t**6+429*t**7
print('K pairings', [B(K,t**j) for j in range(1,7)], sp.diff(K,t).subs(t,0), K.subs(t,1), 'kappa', B(K,1))
# moment formula (1)
i,j=3,4
print('mom', B(J(J(t**i)),t**j), sp.factorial(i)*sp.factorial(j)/sp.factorial(i+j+3))
# B symmetric
print('sym', B(t**2*(1-t),t**3), B(t**3,t**2*(1-t)))
# I-beta: J^2 q, q=t^2(t-1)^2
q=t**2*(t-1)**2
print('J2q*60', sp.expand(60*J(J(q))))
# II-beta integrated eq: q=t(t-c)(t-c/2)(t-Y); 120 N(J^2 q) with N(t^j)=n_j
c,Y=sp.symbols('c Y')
q2=t*(t-c)*(t-c/2)*(t-Y)
print('120J2q', sp.expand(120*J(J(q2))))
# smoothstep: II: a = k^3(6k^2-15k+10) equals Jq(k)/Jq(1) with q at c=1
k=sp.symbols('k')
q1=t*(t-1)*(t-sp.Rational(1,2))*(t-k)
print('a check', sp.factor(J(q1).subs(t,k)/J(q1).subs(t,1)))
