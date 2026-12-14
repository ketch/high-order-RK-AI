import sympy as sp
t=sp.symbols('t')
K=t-27*t**2+225*t**3-825*t**4+1485*t**5-1287*t**6+429*t**7
def B(f,g): return sp.integrate(sp.expand(f*g.subs(t,1-t)),(t,0,1))
J=lambda f: sp.integrate(f,(t,0,t))
print("K pairs V6:",[B(K,t**j) for j in range(1,7)], "K'(0)",sp.diff(K,t).subs(t,0),"K(1)",K.subs(t,1),"int K",B(K,sp.Integer(1)))
fs=sp.symbols('f1:7'); f=sum(fs[i]*t**(i+1) for i in range(6))
m=[sp.expand(B(J(f),t**j)) for j in range(0,7)]
G=sp.Matrix([[m[j].coeff(fs[i]) for i in range(6)] for j in range(1,7)])
print("G entries i!j!/(i+j+2)!:", all(G[j-1,i-1]==sp.factorial(i)*sp.factorial(j)/sp.factorial(i+j+2) for i in range(1,7) for j in range(1,7)))
w=sp.Matrix([[m[0].coeff(fs[i]) for i in range(6)]])
print("m0 coeffs", list(w))
theta=w*G.inv(); print("theta",list(theta))
y,z,s,beta,xi=sp.symbols('y z s beta xi')
Dop=lambda om,g: sp.expand((t-om)*sp.diff(g,t)+om*sp.diff(g,t).subs(t,0)*sp.diff(K,t))
u=Dop(z,f)+s*f
lhs=sp.expand(Dop(y,u)+u-beta*f)
mm=[sp.expand(B(J(lhs),t**j)) for j in range(0,7)]
ms=sp.symbols('m1:7')
sol=G.inv()*sp.Matrix(ms)
sub={fs[i]:sol[i] for i in range(6)}
Om2,Om1=sp.symbols('Omega2 Omega1'); nu=sp.symbols('nu0:7')
norm={ms[i]:xi**(i+1)*nu[i+1] for i in range(6)}
nu0expr=sp.expand(m[0].subs(sub).subs(norm))
for j in range(2,7):
    expr=sp.expand(mm[j].subs(sub).subs({y:1-xi*Om2,z:1-xi*Om1}).subs(norm))
    pred=j*(j-1)*Om2*Om1*nu[j-2]+j*(Om2*s-(j+1)*(Om2+Om1))*nu[j-1]+((j+1)*(j+2-s)-beta)*nu[j]
    pred=pred.subs(nu[0],nu0expr)
    print("row",j,"residual",sp.simplify(sp.expand(expr-xi**j*pred)))
# row 1
Jf1=sp.expand(J(f).subs(t,1).subs(sub).subs(norm)); f1=sp.expand(fs[0].subs(sub).subs(norm))
expr=sp.expand(mm[1].subs(sub).subs({y:1-xi*Om2,z:1-xi*Om1}).subs(norm))
pred=Om2*(xi*Om1*Jf1+(s-2)*nu0expr+(1-xi*Om1)*f1/56)-2*Om1*nu0expr-(2*(s-3)+beta)*nu[1]
print("row1 residual",sp.simplify(sp.expand(expr-xi*pred)))
# m_j(D_z f) formula
Dzf=Dop(z,f)
for j in range(1,7):
    lhs1=sp.expand(B(J(Dzf),t**j)); rhs1=sp.expand(j*(1-z)*m[j-1]-(j+2)*m[j])
    assert sp.expand(lhs1-rhs1)==0
print("m_j(D_z f)=j(1-z)m_{j-1}-(j+2)m_j ok for j=1..6")
# JD_z f identity
print("JDzf identity:", sp.expand(J(Dzf)-((t-z)*f-J(f)+z*fs[0]*K)))
