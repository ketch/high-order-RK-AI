"""Exact symbolic checks of the formulas used in the branch-2 argument (own code, sympy)."""
import sympy as S
from math import factorial
t, c, x = S.symbols('t c x')
B = lambda i, j: S.Rational(factorial(i)*factorial(j), factorial(i+j+1))
K = [1, -27, 225, -825, 1485, -1287, 429]
Kp = sum(k*t**(j+1) for j, k in enumerate(K))
# 1. K is the end polynomial: B(K, t^j) = 0 for j = 1..6, K'(0) = 1, K(1) = 1
assert all(sum(K[i-1]*B(i, j) for i in range(1, 8)) == 0 for j in range(1, 7))
assert S.diff(Kp, t).subs(t, 0) == 1 and Kp.subs(t, 1) == 1
print('[X] B(K,t^j)=0 (j=1..6), K\'(0)=K(1)=1')
# 2. first row of the inverse 6x6 pairing matrix
G = S.Matrix(6, 6, lambda i, j: B(i+1, j+1))
row = list(G.inv()[0, :])
assert row == [-336, 7560, -50400, 138600, -166320, 72072] == [-56*(7-j)*K[j-1] for j in range(1, 7)]
print('[X] first row of the inverse pairing matrix = -56(7-j)K_j')
# 3. u_1 = -56(6 Phi - c Phi') for arbitrary minors M_j
M = S.symbols('M1:8')
Phi = sum(K[j-1]*M[j-1]*c**(j-1) for j in range(1, 8))
psi = [M[j-1]*c**(j-1) for j in range(1, 7)]
u1 = sum(row[j]*psi[j] for j in range(6))
assert S.expand(u1 + 56*(6*Phi - c*S.diff(Phi, c))) == 0
print('[X] u_1 = -56(6 Phi - c Phi\')')
# 4. two-point moments: Delta, sigma, pi and the nodal quadratic
R_, S_, l, k = S.symbols('R S l k')
m = [R_*l**j + S_*k**j for j in range(4)]
Dl = S.factor(m[0]*m[2]-m[1]**2); sg = S.factor(m[0]*m[3]-m[1]*m[2]); pi = S.factor(m[1]*m[3]-m[2]**2)
assert S.expand(Dl - R_*S_*(l-k)**2) == 0
assert S.expand(Dl*x**2 - sg*x + pi - R_*S_*(l-k)**2*(x-l)*(x-k)) == 0
print('[X] Delta = RS(l-k)^2 and Delta x^2 - sigma x + pi = RS(l-k)^2 (x-l)(x-k)')
# 5. rank-loss second differences and the converse (affine ratios => rank <= 5)
mm, n, o, h, v = S.symbols('m n o h v')
V = [mm, n, o, h, v]
r = [S.Rational(i*(i+1), 5-i)*V[i]/V[i-1] for i in range(1, 5)]
e1 = S.factor(r[0]-2*r[1]+r[2]); e2 = S.factor(r[1]-2*r[2]+r[3])
assert S.expand(S.numer(S.together(e1)) * 1) != 0
assert S.simplify(e1*2*mm*n*o - (n**2*o - 8*mm*o**2 + 12*mm*n*h)) == 0
assert S.simplify(e2*n*o*h/2 - (o**2*h - 6*n*h**2 + 10*n*o*v)) == 0
def Q2(vv):
    f = sum(vv[i]*t**(i+1) for i in range(5))
    J = lambda p: S.integrate(p, (t, 0, t))
    cols = [f, t*f, t**2*f, J(f), t*J(f), J(J(f))]
    return S.Matrix(7, 6, lambda i, j: S.Poly(cols[j], t).coeff_monomial(t**(i+1)))
al, be = S.symbols('alpha beta')
vv = [S.Integer(1)]
for i in range(1, 5):
    vv.append(vv[-1]*S.Rational(5-i, i*(i+1))*(al + be*i))
assert Q2(vv).rank(simplify=True) <= 5
print('[X] second differences as in last_pair/README; affine ratios give rank <= 5 (generic alpha, beta)')
# 6. divisibility orders of the raw cofactors in v1 and v5
vs = S.symbols('v1:6')
Q = Q2(list(vs))
ords = []
for rr in range(7):
    mnr = S.factor(Q.minor_submatrix(rr, 0).det() if False else Q[[i for i in range(7) if i != rr], :].det())
    p = S.Poly(mnr, *vs)
    o1 = min(mon[0] for mon in p.monoms()); o5 = min(mon[4] for mon in p.monoms())
    ords.append((o1, o5))
print('[X] (v1-order, v5-order) of the seven raw cofactors:', ords)
assert [a for a, _ in ords] == [0, 1, 2, 2, 2, 2, 2] and [b for _, b in ords][:6] == [1]*6
