# Checker B, round 7: the positive-dimensional part of the scale-zero system (case n_1 != 0): over the roots of
# 6k^2 - 15k + 10, with X = T = k, s = 3, beta = 6 - 2s = 0, rows 2..6 at c = 0 vanish for every D (exact, SymPy).
import sympy as sp
k,X,D,T,s=sp.symbols('k X D T s')
phi=6*k**2-15*k+10
a=[sp.Integer(1)];b=[sp.Integer(0)]
for i in range(1,6):
    a.append(sp.expand(X*a[-1])); b.append(sp.expand(X*b[-1]+k**i-k**3*phi))
L=lambda v: sp.expand(4*v[5]-(9+6*k)*v[4]+(5+15*k)*v[3]-10*k*v[2])
La,Lb=L(a),L(b)
n=[sp.expand(a[j]*Lb-b[j]*La) for j in range(6)]
g=n[0]
for x in n[1:]: g=sp.gcd(g,x)
n=[sp.cancel(x/g) for x in n]
nn={0:0}; nn.update({j:n[j-1] for j in range(1,7)})
print("n_j at X=k:", [sp.factor(nn[j].subs(X,k)) for j in range(1,7)])
beta=6-2*s
rows=[sp.factor(sp.expand(j*(j-1)*D*T*nn[j-2]+j*D*s*nn[j-1]-j*(j+1)*(D+T)*nn[j-1]-beta*nn[j]-(j+1)*s*nn[j]+(j+1)*(j+2)*nn[j]).subs({X:k,T:k})) for j in range(2,7)]
for r in rows: print(r)
print("--- at s = 3, X = T = k, modulo 6k^2-15k+10:")
for r in rows:
    e = sp.expand(r.subs(s, 3))
    print(sp.rem(sp.Poly(e, k), sp.Poly(6*k**2-15*k+10, k)).as_expr())
print("n_1, n_6, X, D-free at 6k^2-15k+10: n_1 rem", sp.rem(sp.expand(nn[1].subs(X,k)), 6*k**2-15*k+10, k), " n_6 rem", sp.rem(sp.expand(nn[6].subs(X,k)), 6*k**2-15*k+10, k))
