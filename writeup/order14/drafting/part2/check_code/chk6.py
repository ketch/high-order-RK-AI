import sympy as sp
x,H,v2=sp.symbols('x H v2')
v={2:v2}
for j in range(2,6): v[j+1]=sp.expand(x*v[j]+j*H)
L=sp.expand(2*v[6]-6*v[5]+5*v[4]); LP=L.coeff(v2); LD=L.coeff(H)
n={j:sp.expand(v[j].subs({v2:LD,H:-LP})) for j in range(2,7)}
print({j:sp.factor(n[j]) for j in n})
M=sp.Matrix([[j for j in range(2,6)],[n[j] for j in range(2,6)],[n[j+1]/(j+1) for j in range(2,6)]])
mins=[sp.factor(M[:, list(cs)].det()) for cs in [(0,1,2),(0,1,3),(0,2,3),(1,2,3)]]
g=mins[0]
for mm in mins[1:]: g=sp.gcd(g,mm)
print('gcd',sp.factor(g))
print('at x=0',[n[j].subs(x,0) for j in range(2,7)],'x=1',[sp.factor(n[j].subs(x,1)) for j in range(2,7)])
