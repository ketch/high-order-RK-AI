"""Section 3. EXACT rational five-stage explicit scheme of order five for y'=M(t)y when stage i applies a linear combination
sum_j W[i][j] M(x_j h) of sampled matrices instead of a single sample M(c_i h).  Checks all 31 order conditions in rationals,
then a convergence test on a non-commuting problem.   python3 five_products_order_five.py"""
import sympy as sp, numpy as np
from sympy import Rational as Q
from functional_model import words, target
c2, c3, c4 = Q(1, 2), Q(1, 3), Q(2, 3); c = sp.Matrix([0, c2, c3, c4, 1])
b = sp.Matrix([[Q(37, 240), Q(7, 15), Q(9, 80), Q(9, 80), Q(37, 240)]])
assert all(sum(b[i]*c[i]**k for i in range(5)) == Q(1, k+1) for k in range(4))
u = sp.symbols('u3:6')                                         # u = A c, u_2 = 0
s = sp.solve([b[2]*c3**k*u[0]+b[3]*c4**k*u[1]+b[4]*u[2]-[Q(1, 6), Q(1, 8), Q(1, 10)][k] for k in range(3)], u)
u3, u4 = s[u[0]], s[u[1]]; a32 = u3/c2
v4 = (Q(1, 60)-b[2]*(1-c3)*c2*u3)/(b[3]*(1-c4)); a43 = (v4-c2*u4)/(c3*(c3-c2)); a42 = (u4-a43*c3)/c2
a54 = b[3]*(1-c4)/b[4]; a53 = (b[2]*(1-c3)-b[3]*a43)/b[4]; a52 = (b[1]*(1-c2)-b[2]*a32-b[3]*a42)/b[4]   # D(1)
A = sp.zeros(5); A[2, 1] = a32; A[3, 1] = a42; A[3, 2] = a43; A[4, 1] = a52; A[4, 2] = a53; A[4, 3] = a54
for i in range(1, 5): A[i, 0] = c[i]-sum(A[i, :])
assert (b*A-b*(sp.eye(5)-sp.diag(*c))).is_zero_matrix
# d2 = functional values on M_2 (c^2 for Runge-Kutta): five linear equations; d3: two; d4: one
D = sp.diag(*c); Ac = A*c
rows = [list(b), list(b*D), list(b*sp.diag(*Ac)), list(b*D*D), list(b*D*A)]
d2 = sp.Matrix(rows).LUsolve(sp.Matrix([Q(1, 3), Q(1, 4), Q(1, 10), Q(1, 5), Q(1, 15)]))
c_sq = c.multiply_elementwise(c); d3 = c_sq.multiply_elementwise(c); d4 = d3.multiply_elementwise(c)
def fix(d, R, r):     # smallest change of d meeting R d = r
    R = sp.Matrix(R); return d + R.T*(R*R.T).LUsolve(sp.Matrix(r)-R*d)
d3 = fix(d3, [list(b), list(b*D)], [Q(1, 4), Q(1, 5)]); d4 = fix(d4, [list(b)], [Q(1, 5)])
lam = [sp.ones(5, 1), c, d2, d3, d4]; n = 0
for w in words(5):
    v = sp.ones(5, 1)
    for k, g in enumerate(reversed(w)): v = lam[g-1].multiply_elementwise(A*v if k else v)
    t = target(w); assert (b*v)[0] == Q(t.numerator, t.denominator), w; n += 1
assert n == 31
print('all 31 conditions hold exactly'); print('A ='); sp.pprint(A); print('b =', list(b)); print('c =', list(c))
print('functional on t^2:', list(d2), ' (c^2 =', list(c_sq), ')\nfunctional on t^3:', list(d3), '\nfunctional on t^4:', list(d4))
x = [Q(i, 4) for i in range(5)]; V = sp.Matrix(5, 5, lambda k, j: x[j]**k if k else 1)
W = (V.LUsolve(sp.Matrix(5, 5, lambda k, i: lam[k][i]))).T       # stage i uses sum_j W[i,j] M(x_j h), x_j = j/4
# convergence: random smooth M(t), reference by many tiny classical RK4 steps in extended precision
Af, bf, Wf = [np.array(m.tolist(), dtype=float) for m in (A, b, W)]
rng = np.random.default_rng(0); G = rng.normal(size=(4, 4, 4))
M = lambda t: G[0]*np.cos(t)+G[1]*np.sin(2*t)+G[2]*np.exp(-t)+G[3]*t*t
def step(y, t, h):
    S = [M(t+j*h/4) for j in range(5)]; K = np.zeros((5, 4))
    for i in range(5): K[i] = sum(Wf[i, j]*S[j] for j in range(5)) @ (y+h*Af[i]@K)
    return y+h*bf[0]@K
from scipy.integrate import solve_ivp
y0 = np.ones(4); ref = solve_ivp(lambda t, y: M(t)@y, (0, 1), y0, method='DOP853', rtol=3e-14, atol=1e-14).y[:, -1]
err = []
for N in (10, 20, 40, 80):
    y = y0
    for k in range(N): y = step(y, k/N, 1/N)
    err.append(np.abs(y-ref).max())
print('errors N=10,20,40,80:', ['%.2e' % e for e in err], 'observed orders', ['%.2f' % np.log2(a/b_) for a, b_ in zip(err, err[1:])])
