"""Exact identities used for the predictor [X]. sympy, rational functions in s, h, eta, y. usage: ident22.py"""
import sympy as sp
t, s, h, eta, y, x1 = sp.symbols('t s h eta y x1'); J = lambda f: sp.integrate(sp.expand(f), (t, 0, t)) if False else sp.expand(sum(c*t**(m[0]+1)/(m[0]+1) for m, c in sp.Poly(f, t).terms())); I01 = lambda f: sp.expand(J(f)).subs(t, 1); z = lambda e: sp.expand(e) == 0
L = sum((-1)**(6+k)*sp.factorial(6+k)/(sp.factorial(k)**2*sp.factorial(6-k))*t**k for k in range(7)); q = sp.expand(t*(1-t)*sp.diff(L, t)); Q = sp.expand((t-s)*q); Jq = J(q)
def seedrows(f, j): return [f.subs(t, 0), f.subs(t, 1)]+[I01(t**k*f) for k in range(12-j)]          # rows of the seed of order >= j: value at 0, value at 1, b C^k (order 11-k)
def dim(j): M = sp.Matrix([[sp.Integer(int(i == 0)) for i in range(j+1)], [1]*(j+1)]+[[sp.Rational(1, i+k+1) for i in range(j+1)] for k in range(12-j)]); return j+1-M.rank()
print('dimension of the common kernel of the seed rows of order >= j on P_j, j = 6..10:', [dim(j) for j in range(6, 11)])
print('q in U(7):', all(z(e) for e in seedrows(q, 7))); print('Q = (t-s)q, Jq in U(8):', all(z(e) for f in (Q, Jq) for e in seedrows(f, 8))); five = [Q, Jq, J(Jq), J(Q), t*Q]; print('Q, Jq, J^2q, JQ, tQ in the kernel in degree 9:', all(z(e) for f in five for e in seedrows(sp.expand(f), 9)))
def rk(P, d): return sp.Matrix([[sp.Poly(f, t).coeff_monomial(t**k) for k in range(d+1)] for f in P])
M = rk(five, 9)[:, 5:]; print('their determinant on t^5..t^9:', sp.factor(M.det()))
print('(t-s)Jq = JQ + J^2 q (so T needs no further condition):', z((t-s)*Jq-J(Q)-J(Jq)))
A0, A1, A2 = J(Q), sp.expand((t-h)*Q), sp.expand(J(Jq)-eta*Q); print('J((t-h)Q) = (t-y)JQ + (y-h)JQ - J^2 Q (so T((t-y)JQ) = T(J^2 Q) = T(JQ) = 0 gives T(J((t-h)Q)) = 0):', z(J(A1)-((t-y)*A0+(y-h)*A0-J(A0))))
c = sp.symbols('c1:10'); u = sum(ci*t**(i+1) for i, ci in enumerate(c)); print('int_0^x t u = x int_0^x u - int_0^x Ju (so T3 = int_0^x1 with T3(Ju) = 0 has the node x1):', z((J(t*u)-t*J(u)+J(J(u)))))
print('int_0^1 t u = int_0^1 u - int_0^1 Ju (formula for the fourth mark):', z(I01(t*u)-I01(u)+I01(J(u))))
