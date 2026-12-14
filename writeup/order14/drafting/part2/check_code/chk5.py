import sympy as sp
t,w,a0,a1,a2,a3,G=sp.symbols('t w a0 a1 a2 a3 G')
def J(p): return sp.integrate(p,(t,0,t))
fs=sp.symbols('f1:6')
f=sum(fs[i-1]*t**i for i in range(1,6))
R=sp.expand((a0+a1*t)*(t-w)*f+a2*(t-w)*J(f)+a3*J(J(f)))
fc=lambda i: fs[i-1] if 1<=i<=5 else 0
ok=True
for j in range(2,8):
    pred=fc(j)*0  # placeholder
    pred=(-w*a0)*0
for j in range(1,8):
    c=sp.Poly(R,t).coeff_monomial(t**j)
    if j==1: print('t^1 coeff', sp.factor(c))
    else:
        # normalized: a0=-1/w, divide by -w a0 =1 ? check formula f_j+(a-bw-dw/j)f_{j-1}+(b+d/(j-1)+e/(j(j-1)))f_{j-2} with a=a0 etc
        pred=fc(j)*0
        form=( -w*a0*fc(j) )  # leading term coefficient of f_j is -w a0
        # README formula assumes a0=-1/w so -w a0 = 1
        cc=sp.expand(c.subs(a0,-1/w))
        pr=sp.expand(fc(j)+(-1/w-a1*w-a2*w/j)*fc(j-1)+(a1+a2/(j-1)+a3/(j*(j-1)))*fc(j-2))
        print(j, sp.simplify(cc-pr)==0)
# Sec 7 last identity
h=sum(sp.symbols('h1:6')[i-1]*t**i for i in range(1,6))
print('ident', sp.expand((t-G)*J(h)-J(J(h))-J((t-G)*h)))
# I-alpha F2: roots u,v of 6t^2-15ct+10c^2 satisfy 4(u+v)^2=15uv
c=sp.symbols('c')
print('Ia', sp.simplify(4*(sp.Rational(15,6)*c)**2-15*sp.Rational(10,6)*c**2))
print('Jq/t^3', sp.factor(J(t**2*(t-c)**2)/t**3))
# valuation two II-alpha rows j=2..5: y^j-a, j(y^j-a), j(y^{j-1}-a), a=y^3(6y^2-15y+10)
y=sp.symbols('y'); a=y**3*(6*y**2-15*y+10)
M=sp.Matrix([[y**j-a for j in range(2,6)],[j*(y**j-a) for j in range(2,6)],[j*(y**(j-1)-a) for j in range(2,6)]])
mins=[M[:, list(cs)].det() for cs in [(0,1,2),(0,1,3),(0,2,3),(1,2,3)]]
g=mins[0]
for mm in mins[1:]: g=sp.gcd(g,mm)
print('IIa val2 gcd', sp.factor(g))
