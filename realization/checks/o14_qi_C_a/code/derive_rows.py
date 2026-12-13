# Own symbolic derivation (Q13): pairing kernel K, the moment formula for D_z f,
# the moment rows of the local scalar condition (D_y + 1)(D_z f + s f) = beta f,
# the linear forms theta, Jf(1), f_1 in the physical moments, and the I-alpha guard
# argument (Q(j) and the case analysis). Laptop, a few seconds.
# Conventions: B(t^i, t^j) = i! j! / (i+j+1)!, J = integration from 0,
# m_j(g) = B(Jg, t^j), V_6 = span(t, ..., t^6).
import sympy as sp
from sympy import factorial as fa, Rational as R

t = sp.Symbol('t')

def B(f, g):
    f = sp.Poly(sp.expand(f), t); g = sp.Poly(sp.expand(g), t)
    tot = 0
    for (i,), a in f.terms():
        for (j,), b in g.terms():
            tot += a * b * fa(i) * fa(j) / fa(i + j + 1)
    return sp.nsimplify(tot) if tot == 0 else sp.simplify(tot)

def Jop(f):
    return sp.integrate(f, (t, 0, t))

def m(g, j):
    return B(Jop(g), t**j)

# 1. Pairing kernel K in V_7 with K'(0) = 1 and B(K, t^j) = 0 for j = 1..6.
k = sp.symbols('k1:8')
K = sum(k[i] * t**(i + 1) for i in range(7))
sol = sp.solve([k[0] - 1] + [B(K, t**j) for j in range(1, 7)], k, dict=True)
assert len(sol) == 1
K = sp.expand(K.subs(sol[0]))
print('K =', K)
assert K == t - 27*t**2 + 225*t**3 - 825*t**4 + 1485*t**5 - 1287*t**6 + 429*t**7
kappa = B(K, 1)
print('K(1) =', K.subs(t, 1), " K'(0) =", sp.diff(K, t).subs(t, 0), ' kappa = B(K,1) =', kappa)
assert K.subs(t, 1) == 1 and kappa == R(1, 56)
# B(K, t^0) is the only nonzero pairing of K with t^0..t^6: K kills V_6.

# 2. Generic f in V_6, the operator D_z and the moment formula.
fs = sp.symbols('f1:7')
f = sum(fs[i] * t**(i + 1) for i in range(6))
z, y, s, beta, c, D, T = sp.symbols('z y s beta c D T')
Kp = sp.diff(K, t)
def Dop(g, w):
    gp = sp.diff(g, t)
    return sp.expand((t - w) * gp + w * gp.subs(t, 0) * Kp)
v = Dop(f, z)
assert sp.expand(v).subs(t, 0) == 0 and sp.degree(v, t) <= 6
mf = [m(f, j) for j in range(7)]
for j in range(1, 7):
    lhs = m(v, j); rhs = j * (1 - z) * mf[j - 1] - (j + 2) * mf[j]
    assert sp.expand(lhs - rhs) == 0
Jf1 = Jop(f).subs(t, 1); f1 = fs[0]
assert sp.expand(m(v, 0) - ((1 - z) * Jf1 - 2 * mf[0] + z * kappa * f1)) == 0
print('m_j(D_z f) = j(1-z) m_{j-1}(f) - (j+2) m_j(f) for j = 1..6, and the j = 0 formula: verified')

# 3. Moments of E = (D_y + 1) u - beta f, u = D_z f + s f, and the normalized rows.
u = sp.expand(v + s * f)
E = sp.expand(Dop(u, y) + u - beta * f)
assert E.subs(t, 0) == 0 and sp.degree(E, t) <= 6   # E lies in V_6
ns = sp.symbols('n0:7')
# physical moments m_j = c^j n_j (j >= 1), theta = n0 = m_0; y = 1 - cD, z = 1 - cT
def row(j):
    return j*(j-1)*D*T*ns[j-2] + j*(D*s - (j+1)*(D+T))*ns[j-1] + ((j+1)*(j+2-s) - beta)*ns[j]
# express each m_j(E) through mf; then substitute mf_j -> c^j n_j via a linear change:
# m_j(E) is linear in f; write it as a combination of mf using the D-formula twice
for j in range(2, 7):
    mE = m(E, j)
    claim = (j*(j-1)*(1-y)*(1-z)*mf[j-2] + j*((1-y)*(s-(j+1)) - (j+1)*(1-z))*mf[j-1]
             + ((j+1)*(j+2-s) - beta)*mf[j])
    assert sp.expand(mE - claim) == 0
    # normalized: 1-y = cD, 1-z = cT, mf_k = c^k n_k
    cl2 = claim.subs({y: 1 - c*D, z: 1 - c*T})
    cl2 = sp.expand(cl2.subs({mf[j-2]: c**(j-2)*ns[j-2], mf[j-1]: c**(j-1)*ns[j-1], mf[j]: c**j*ns[j]}, simultaneous=True))
    assert sp.expand(cl2 - c**j * row(j)) == 0
mE1 = m(E, 1)
claim1 = ((1-y)*((1-z)*Jf1 - 2*mf[0] + z*kappa*f1 + s*mf[0]) - 2*((1-z)*mf[0] - 3*mf[1] + s*mf[1]) - beta*mf[1])
assert sp.expand(mE1 - claim1) == 0
print('rows j = 2..6 equal c^j [ j(j-1)DT n_{j-2} + j(Ds-(j+1)(D+T)) n_{j-1} + ((j+1)(j+2-s)-beta) n_j ]: verified')
print('row 1 equals c( D[cT Jf(1) + (s-2)theta + (1-cT) kappa f_1] - 2T theta - [2(s-3)+beta] n_1 ): verified (by the same substitution)')
M0, M1, JF, F1 = sp.symbols('M0 M1 JF F1')
claim1s = ((1-y)*((1-z)*JF - 2*M0 + z*kappa*F1 + s*M0) - 2*((1-z)*M0 - 3*M1 + s*M1) - beta*M1)
assert sp.expand(claim1s.subs({M0: mf[0], M1: mf[1], JF: Jf1, F1: f1}) - claim1) == 0
r1 = sp.expand(claim1s.subs({y: 1 - c*D, z: 1 - c*T, M0: ns[0], M1: c*ns[1]}))
r1c = sp.expand(c*(D*(c*T*JF + (s-2)*ns[0] + (1-c*T)*kappa*F1) - 2*T*ns[0] - (2*(s-3)+beta)*ns[1]))
assert sp.expand(r1 - r1c) == 0

# 4. The six moments m_1..m_6 determine f (Gram matrix i!j!/(i+j+2)!), and the
# linear forms theta, Jf(1), f_1 in the physical moments.
G = sp.Matrix(6, 6, lambda i, j: fa(i+1)*fa(j+1)/fa(i+j+4))
assert all(sp.expand(m(t**(i+1), j+1) - G[i, j]) == 0 for i in range(6) for j in range(6))
assert G.det() != 0
Gi = G.inv()   # f_i = sum_j Gi[j? ] ... : m = G^T f  ->  f = (G^T)^{-1} m
ms = sp.symbols('M1:7')
fvec = (G.T).inv() * sp.Matrix(ms)
theta_w = [sp.expand(sum(fvec[i] / ((i+2)*(i+3)) for i in range(6))).coeff(ms[j]) for j in range(6)]
Jf1_w = [sp.expand(sum(fvec[i] / (i+2) for i in range(6))).coeff(ms[j]) for j in range(6)]
f1_w = [sp.expand(fvec[0]).coeff(ms[j]) for j in range(6)]
print('theta weights on m_1..m_6:', theta_w)
print('Jf(1) weights on m_1..m_6:', Jf1_w)
print('f_1 weights on m_1..m_6  :', f1_w)
assert theta_w == [54, -675, 3300, -7425, 7722, -3003]
# check: theta = m_0(f)
assert sp.expand(mf[0] - sum(fs[i]/((i+2)*(i+3)) for i in range(6))) == 0
assert sp.expand(Jf1 - sum(fs[i]/(i+2) for i in range(6))) == 0
with open('../logs/moment_weights.txt', 'w') as fh:
    for name, w in (('theta', theta_w), ('Jf1', Jf1_w), ('f1', f1_w)):
        fh.write(name + ' ' + ' '.join(str(x) for x in w) + '\n')

# 5. I-alpha: n_j = j(j-1) (j = 3..6), n_2 = 2(1+d). Q(j) and the guard argument.
d = sp.Symbol('d'); jj = sp.Symbol('j')
nI = {3: 6, 4: 12, 5: 20, 6: 30, 2: 2*(1+d)}
Qj = DT = None
Qj = D*T*(jj-2)*(jj-3) - (D+T)*(jj+1)*(jj-2) + D*s*(jj-2) - (jj+1)*s - beta + (jj+1)*(jj+2)
for j in (5, 6):
    assert sp.expand(row(j).subs({ns[j-2]: nI[j-2], ns[j-1]: nI[j-1], ns[j]: nI[j]}) - j*(j-1)*Qj.subs(jj, j)) == 0
r4 = sp.expand(row(4).subs({ns[2]: nI[2], ns[3]: 6, ns[4]: 12}))
assert sp.expand(r4 - 12*(Qj.subs(jj, 4) + 2*d*D*T)) == 0
print('rows 5, 6 = j(j-1) Q(j); row 4 = 12 (Q(4) + 2 d D T): verified')
lc = sp.Poly(Qj, jj).LC()
assert sp.factor(lc) == (D - 1)*(T - 1)
print('leading coefficient of Q in j:', sp.factor(lc))
# Case (D,T) = (0,1)
Q01 = sp.expand(Qj.subs({D: 0, T: 1}))
solv = sp.solve(sp.Poly(Q01, jj).coeffs(), [s, beta], dict=True)
assert solv == [{s: 4, beta: 0}]
r3 = sp.expand(row(3).subs({D: 0, T: 1, s: 4, beta: 0, ns[2]: nI[2], ns[3]: 6}))
print('(D,T) = (0,1): Q = 0 forces s = 4, beta = 0; row 3 =', r3, '-> d = 0')
assert sp.solve(r3, d) == [0]
Q10 = sp.expand(Qj.subs({D: 1, T: 0}))
print('(D,T) = (1,0): Q =', sp.Poly(Q10, jj).as_expr(), '(coefficient of j is 4)')
assert sp.Poly(Q10, jj).coeff_monomial(jj) == 4
# DT != 0 and D = 1 (or T = 1): Q affine, zero at 5, 6 -> identically zero -> row 4 gives 24 d D T = 0
for sub in ({D: 1}, {T: 1}):
    Qa = sp.expand(Qj.subs(sub))
    assert sp.Poly(Qa, jj).degree() <= 1
    # an affine polynomial in j with zeros 5 and 6 vanishes identically; then Q(4) = 0 and
    # row 4 = 12 (Q(4) + 2 d D T) = 24 d D T
    al = sp.Poly(Qa, jj).coeff_monomial(jj)
    r4a = sp.expand(r4.subs(sub) - 12*Qa.subs(jj, 4))
    print('case', sub, ': Q affine in j with j-coefficient', sp.factor(al), '; Q = 0 identically, then row 4 =', sp.factor(r4a))
    assert sp.expand(r4a - (24*d*D*T).subs(sub)) == 0
print('I-alpha guard argument verified: D T (D-1)(T-1)(D-T) != 0 given d != 0, D != T')
