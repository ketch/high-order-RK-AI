import sympy as sp
t=sp.symbols('t')
def J(p): return sp.integrate(p,(t,0,t))
x,H,k,lam=sp.symbols('x H k lam')
# I-beta: v_{j+1}=x v_j + j H, j=2..5, plus 2v6-6v5+5v4=0
v2=sp.symbols('v2')
v={2:v2}
for j in range(2,6): v[j+1]=sp.expand(x*v[j]+j*H)
L=sp.expand(2*v[6]-6*v[5]+5*v[4])
LP=L.coeff(v2); LD=L.coeff(H)
print('gcd L(P),L(D):', sp.gcd(sp.Poly(LP,x),sp.Poly(LD,x)))
sol={v2:LD, H:-LP}
w=[sp.expand(v[j].subs(sol)) for j in range(2,7)]
a,b,c,d,e=w
id3=-20*c**3+44*b*c*d-26*b**2*e-27*a*d**2+29*a*c*e
id4=-87*c**2*d**2+125*c**3*e+116*b*d**3-188*b*c*d*e+32*b**2*e**2+2*a*d**2*e
print('Ib ids', sp.expand(id3), sp.expand(id4))
# II-alpha v_j=j(k^{j-1}-A), A=k^3(6k^2-15k+10)
A=k**3*(6*k**2-15*k+10)
a,b,c,d,e=[j*(k**(j-1)-A) for j in range(2,7)]
id3=-675*c**3+1440*b*c*d-800*b**2*e-864*a*d**2+900*a*c*e
id4=-4725*c**2*d**2+7200*c**3*e+6480*b*d**3-11160*b*c*d*e+2000*b**2*e**2+216*a*d**2*e
print('IIa ids', sp.expand(id3), sp.expand(id4))
# weighted homogeneity: monomial index sums
# A2 dependent shape: (t-w)(tf-(m+1)Jf)=D J^2 f, D=(5-m)*7 ; recurrence a_{i+1}=((i-m)(i+2)-D)/((i+1)(i+1-m)) a_i in units of w
for m in range(1,5):
    w=1
    D=(5-m)*7
    coef={m:sp.Integer(1)}
    for i in range(m,5):
        coef[i+1]=sp.Rational((i-m)*(i+2)-D,(i+1)*(i+1-m))*coef[i]
    f=sum(coef[i]*t**i for i in coef)
    r=sp.expand((t-1)*(t*f-(m+1)*J(f))-D*J(J(f)))
    print('A2dep m',m,'resid',r, 'f',[coef[i] for i in sorted(coef)])
