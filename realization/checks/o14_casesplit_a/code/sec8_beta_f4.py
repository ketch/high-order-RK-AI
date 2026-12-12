"""Independent check of the opposite-state exclusions I-beta F4 and II-alpha F4 of README Section 8, using the
degree-3 and degree-4 identities of README Section 3 (table) in the moments n_2..n_6 of N = B(J^2 f, .)."""
import sympy as S, sys
from polyops import *
from sec8_curve import Fshape, phys, b, k
x, H, kk = S.symbols('x H kk')
coef = {'Ib': ([-20, 44, -26, -27, 29], [-87, 125, 116, -188, 32, 2]),
        'IIa': ([-675, 1440, -800, -864, 900], [-4725, 7200, 6480, -11160, 2000, 216])}
def ids(state, v):
    a_, b_, c_, d_, e_ = v
    c3, c4 = coef[state]
    m3 = [c_**3, b_*c_*d_, b_**2*e_, a_*d_**2, a_*c_*e_]
    m4 = [c_**2*d_**2, c_**3*e_, b_*d_**3, b_*c_*d_*e_, b_**2*e_**2, a_*d_**2*e_]
    return [sum(p*q for p, q in zip(c3, m3)), sum(p*q for p, q in zip(c4, m4))]
# positive controls on the parametrizations of Section 3 (with a physical scale s)
s = S.symbols('s')
P = {2: S.Integer(1)}; D = {2: S.Integer(0)}
for j in range(2, 6):
    P[j+1] = x*P[j]; D[j+1] = x*D[j] + j
L = lambda V: 2*V[6] - 6*V[5] + 5*V[4]
vb = [S.expand((P[j]*L(D) - D[j]*L(P))*s**j) for j in range(2, 7)]
aa = kk**3*(6*kk**2 - 15*kk + 10)
va = [S.expand(j*(kk**(j-1) - aa)*s**j) for j in range(2, 7)]
print("[X] control: identities vanish on I-beta:", [S.expand(e) == 0 for e in ids('Ib', vb)],
      "II-alpha:", [S.expand(e) == 0 for e in ids('IIa', va)])
m = int(sys.argv[1]); state = sys.argv[2]
f = phys(Fshape(m, b), k)
rows = []
for (a, d) in [(0, 1), (1, 1), (0, 2), (1, 2), (0, 3)]:
    h = f
    for _ in range(d): h = J(h)
    rows.append([S.expand(B(T(h, a), mono(j))) for j in range(1, 6)])
Pm = [p for p, e in S.factor_list(S.factor(S.Matrix(rows).det()))[1] if S.degree(p, k) > 1][0]
n = [S.expand(B(J(J(f)), mono(j))) for j in range(2, 7)]
g = None
for i, e in enumerate(ids(state, n)):
    e = S.numer(S.together(S.expand(e)))
    r = S.Poly(S.resultant(S.Poly(e, k), S.Poly(Pm, k)).as_expr(), b)
    print("identity %d: Res_k degree in b %d" % (i, r.degree()), flush=True)
    g = r if g is None else S.Poly(S.gcd(g.as_expr(), r.as_expr()), b)
print("[X] m=%d, opposite %s F4: gcd in b:" % (m, state), S.factor(g.as_expr()))
