# Check B of task B1 (o14_qi_B1_b): own derivation of the II-beta source equations from the definitions
# (cgpt/order14-24/README.md Secs. 1, 3, 9; interior/README.md "The opening equations common to the branches").
# Nothing here is imported from cgpt/. Output: logs/derive.log.
#
# Notation: B(f,g) = int_0^1 f(t) g(1-t) dt; K = t - 27t^2 + ... + 429t^7; kappa = B(K,1);
# D_z v = (t-z) v' + z v'(0) K'; f in V_6 = t P_5; u = D_z f + s f; local identity (D_y + 1) u = beta f;
# m_j(g) = B(Jg, t^j); physical scale c: m_j(f) = c^j n_j; D = (1-y)/c, T = (1-z)/c.
import sympy as sp
from sympy import Rational as R, factorial as fa

t, y, z, s, be, c, D, T = sp.symbols('t y z s beta c D T')
fs = sp.symbols('f1:7')
f = sum(fs[i - 1] * t**i for i in range(1, 7))

def B(a, b):
    a = sp.Poly(sp.expand(a), t); b = sp.Poly(sp.expand(b), t)
    r = 0
    for (i,), ca in a.terms():
        for (j,), cb in b.terms():
            r += ca * cb * fa(i) * fa(j) / fa(i + j + 1)
    return sp.expand(r)

def J(a):
    return sp.integrate(a, (t, 0, t))

K = t - 27*t**2 + 225*t**3 - 825*t**4 + 1485*t**5 - 1287*t**6 + 429*t**7
Kp = sp.diff(K, t)
out = []
def say(*a):
    s_ = ' '.join(str(x) for x in a); print(s_); out.append(s_)

# 1. K: K'(0) = K(1) = 1, B(K, t^j) = 0 for j = 1..6 (K kills V_6), kappa = B(K, 1) = 1/56; and the integral
#    definition B(f,g) = int f(t) g(1-t) dt agrees with i! j!/(i+j+1)! (spot check).
say('K\'(0) =', Kp.subs(t, 0), ' K(1) =', K.subs(t, 1), ' B(K,t^j), j=1..6:', [B(K, t**j) for j in range(1, 7)],
    ' kappa =', B(K, 1))
say('pairing spot check B(t^2+t^5, t^3) integral vs formula:',
    sp.integrate((t**2 + t**5) * (1 - t)**3, (t, 0, 1)), B(t**2 + t**5, t**3))

def Dop(lam, v):
    vp = sp.diff(v, t)
    return sp.expand((t - lam) * vp + lam * vp.subs(t, 0) * Kp)

# 2. The local identity as a polynomial: Eid = (D_y + 1) u - beta f, u = D_z f + s f.
u = sp.expand(Dop(z, f) + s * f)
Eid = sp.expand(Dop(y, u) + u - be * f)
PE = sp.Poly(Eid, t)
say('degree of Eid in t:', PE.degree(), ' constant term:', sp.expand(Eid.subs(t, 0)))
m = lambda g, j: B(J(g), t**j)

# 3. Moment map on t P_5: matrix i! j!/(i+j+2)!, i,j = 1..6, nonsingular
Mm = sp.Matrix(6, 6, lambda j, i: fa(i + 1) * fa(j + 1) / fa(i + j + 4))
say('det of the six-moment matrix (i!j!/(i+j+2)!):', Mm.det())
Mi = Mm.inv()
w0 = [sum(R(1, (i + 2) * (i + 3)) * Mi[i, j] for i in range(6)) for j in range(6)]
wJ = [sum(R(1, i + 2) * Mi[i, j] for i in range(6)) for j in range(6)]
wf1 = [Mi[0, j] for j in range(6)]
say('theta = m_0(f) in terms of m_1..m_6:', w0)
say('Jf(1):', wJ, ' f_1:', wf1)

# 4. README rows (bb/README.md "Moments of the scalar identity") versus the moments of Eid.
ns = sp.symbols('n1:7'); th = sp.Symbol('theta')
nn = {0: th}; nn.update({j: ns[j - 1] for j in range(1, 7)})
Jf1, f1s = sp.symbols('Jf1 f1s')
def readme_row(j):
    if j >= 2:
        return j*(j-1)*D*T*nn[j-2] + j*(D*s - (j+1)*(D+T))*nn[j-1] + ((j+1)*(j+2-s) - be)*nn[j]
    return D*(c*T*Jf1 + (s-2)*th + (1 - c*T)*R(1, 56)*f1s) - 2*T*th - (2*(s-3) + be)*nn[1]
subs_f = {y: 1 - c*D, z: 1 - c*T}
mf = {j: m(f, j) for j in range(0, 7)}
subs_n = {th: mf[0], Jf1: J(f).subs(t, 1), f1s: fs[0]}
subs_n.update({ns[j - 1]: mf[j] / c**j for j in range(1, 7)})
for j in range(1, 7):
    lhs = sp.expand(m(Eid, j).subs(subs_f))
    rhs = sp.expand(readme_row(j).subs(subs_n))
    q = sp.simplify(lhs / rhs)
    say(f'row {j}: m_{j}(Eid) / README row_{j} =', q)
# m_j(Eid), j = 1..6 determine Eid (Eid in t P_5 and the moment matrix is nonsingular), so rows 1..6 are the full
# local condition, as long as the ratio above is a unit (a power of c times a constant).

# 5. II-beta opening moments (interior/README.md): A_1 = 1, P_1 = 0, A_{j+1} = X A_j, P_{j+1} = X P_j + F_j,
#    F_j = k^j - k^3 (6k^2 - 15k + 10); N = uA + vP with u e + v p = 0, e = A(J^2 q), p = P(J^2 q),
#    q = t (t-1)(t-1/2)(t-k). Ordinary chart: [u:v] = [p:-e].
k, X = sp.symbols('k X')
F = [None] + [k**j - k**3*(6*k**2 - 15*k + 10) for j in range(1, 6)]
A = [None, 1]; P = [None, 0]
for j in range(1, 6):
    A.append(sp.expand(X*A[j])); P.append(sp.expand(X*P[j] + F[j]))
q = t*(t - 1)*(t - R(1, 2))*(t - k)
J2q = sp.Poly(sp.expand(J(J(q))), t)
def apply(seq, poly):
    return sp.expand(sum(cf * seq[i] for (i,), cf in poly.terms()))
e = apply(A, J2q); p = apply(P, J2q)
say('e = A(J^2 q) =', sp.factor(e))
delta = 6*k*X**2 - 15*k*X + 10*k - 4*X**3 + 9*X**2 - 5*X
say('e / (X^2 delta) =', sp.simplify(e / (X**2 * delta)))
n = [None] + [sp.expand(p*A[j] - e*P[j]) for j in range(1, 7)]
from functools import reduce
g = reduce(sp.gcd, [n[j] for j in range(1, 7)])
say('content of (n_1..n_6) =', sp.factor(g))
# check: N((t - X) t^i) is proportional to F(t^i) and N(J^2 q) = 0
lam = sp.Symbol('lam')
chk1 = [sp.expand(n[i+1] - X*n[i] - (-e)*F[i]) for i in range(1, 6)]
say('n_{i+1} - X n_i - (-e) F_i == 0 for i=1..5:', all(c_ == 0 for c_ in chk1))
say('N(J^2 q) == 0:', sp.expand(apply(n, J2q)) == 0)
# exceptional pencils e = p = 0
res = sp.factor(sp.resultant(sp.expand(e / X**2), p, X))
say('Res_X(e/X^2, p) =', res)
say('e/X^2 and p at the claimed points:')
for (k0, X0) in [(R(3, 2), 2), (R(5, 6), 0)]:
    say('  ', (k0, X0), sp.simplify(e.subs({k: k0, X: X0})), sp.simplify(p.subs({k: k0, X: X0})))
kq = sp.Symbol('kq')
er = sp.rem(sp.expand(p.subs({X: 5 - 3*k})), 9*k**2 - 23*k + 15, k)
say('  p(k, 5-3k) mod 9k^2-23k+15 =', er, '  e(k,5-3k) mod =', sp.rem(sp.expand(e.subs({X: 5 - 3*k})), 9*k**2 - 23*k + 15, k))
