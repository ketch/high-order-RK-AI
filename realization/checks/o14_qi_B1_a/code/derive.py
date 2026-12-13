"""Check A, task B1: own derivation of the II-beta B-B source equations from their definitions.

Derives, with sympy over Q:
 1. the kernel K and kappa = B(K,1);
 2. the moment formula m_j(D_z f) and the six scalar rows of bb/README.md "Moments of the scalar identity";
 3. the theta weights w_j, and the constants giving Jf(1) and f'(0) from the moments (used by the scale rows);
 4. the II-beta opening moments n_j(k, X) on the ordinary chart and on the six exceptional charts, from the
    definitions in interior/README.md (F_j, A_j, P_j, q_4, e, p), compared with bb/systems.json;
 5. the II-beta exceptional opening list (e = p = 0), and the opening-rank content r and quartic vector q.
Definitions used: B(f,g) = int_0^1 f(t) g(1-t) dt; J = integration from 0; m_j(f) = B(Jf, t^j);
D_z v = (t - z) v' + z v'(0) K'.  Run: python3 derive.py SYSTEMS_JSON   (laptop, a few seconds).
"""
import sys, json
import sympy as sp

t, z, y, c, D, T, s, beta = sp.symbols('t z y c D T s beta')
k, X = sp.symbols('k X')

def B(f, g):
    return sp.integrate(sp.expand(f * g.subs(t, 1 - t)), (t, 0, 1))

def J(f):
    return sp.integrate(f, (t, 0, t))

# 1. Kernel K in span(t..t^7) with K'(0) = 1 and B(K, t^j) = 0 for j = 1..6.
ks = sp.symbols('k1:8')
K = sum(ks[i] * t**(i + 1) for i in range(7))
sol = sp.solve([ks[0] - 1] + [B(K, t**j) for j in range(1, 7)], ks, dict=True)[0]
K = sp.expand(K.subs(sol))
kappa = B(K, sp.Integer(1))
print('K =', K, '; K(1) =', K.subs(t, 1), "; K'(0) =", sp.diff(K, t).subs(t, 0), '; kappa =', kappa)
assert kappa == sp.Rational(1, 56) and K.subs(t, 1) == 1
assert sp.expand(K - (t - 27*t**2 + 225*t**3 - 825*t**4 + 1485*t**5 - 1287*t**6 + 429*t**7)) == 0

def Dop(zz, v):
    vp = sp.diff(v, t)
    return sp.expand((t - zz) * vp + zz * vp.subs(t, 0) * sp.diff(K, t))

def m(j, f):
    return B(J(f), t**j)

# 2. Moment formula on a generic f in V_6.
fs = sp.symbols('f1:7')
f = sum(fs[i] * t**(i + 1) for i in range(6))
Dzf = Dop(z, f)
assert sp.expand(Dzf.subs(t, 0)) == 0 and sp.degree(Dzf, t) <= 6
for j in range(1, 7):
    assert sp.expand(m(j, Dzf) - (j * (1 - z) * m(j - 1, f) - (j + 2) * m(j, f))) == 0
assert sp.expand(m(0, Dzf) - ((1 - z) * J(f).subs(t, 1) - 2 * m(0, f) + z * kappa * fs[0])) == 0
print('[X] m_j(D_z f) = j(1-z) m_{j-1}(f) - (j+2) m_j(f) (j>=1); j=0 endpoint formula verified')

# pairing matrix M[i][j] = m_j(t^i) = i! j!/(i+j+2)!  (i, j = 1..6) and its inverse
M = sp.Matrix(6, 6, lambda i, j: m(j + 1, t**(i + 1)))
assert all(M[i, j] == sp.factorial(i + 1) * sp.factorial(j + 1) / sp.factorial(i + j + 4) for i in range(6) for j in range(6))
Minv = M.inv()
# f_i = sum_j Minv[j, i] m_j  since m = M^T f  (m_j = sum_i f_i M[i, j])
ms = sp.symbols('m1:7')
fvec = (M.T).inv() * sp.Matrix(ms)
theta_w = [sp.expand(sum(fvec[i] / ((i + 2) * (i + 3)) for i in range(6))).coeff(ms[j]) for j in range(6)]
jf1_w = [sp.expand(sum(fvec[i] / (i + 2) for i in range(6))).coeff(ms[j]) for j in range(6)]
f1_w = [sp.expand(fvec[0]).coeff(ms[j]) for j in range(6)]
print('theta weights', theta_w)
assert theta_w == [54, -675, 3300, -7425, 7722, -3003]
print('Jf(1) weights', jf1_w)
print("f'(0) weights", f1_w)

# Six rows: apply m_1..m_6 to (D_y + 1)u - beta f, u = D_z f + s f, with m_j(f) = c^j n_j, 1-y = cD, 1-z = cT.
ns = sp.symbols('n1:7')
n0 = sp.Symbol('n0')
fsub = {fs[i]: fvec[i].subs({ms[j]: c**(j + 1) * ns[j] for j in range(6)}) for i in range(6)}
u = sp.expand(Dzf + s * f)
g = sp.expand(Dop(y, u) + u - beta * f)
nn = [n0] + list(ns)
theta_of_f = sum(theta_w[j] * c**(j + 1) * ns[j] for j in range(6))
for j in range(1, 7):
    lhs = sp.expand(m(j, g).subs(fsub).subs({y: 1 - c*D, z: 1 - c*T}))
    if j >= 2:
        rhs = (j*(j-1)*D*T*nn[j-2] + j*(D*s - (j+1)*(D+T))*nn[j-1] + ((j+1)*(j+2-s) - beta)*nn[j]) * c**j
    else:
        Jf1 = sum(jf1_w[i] * c**(i + 1) * ns[i] for i in range(6))
        f1 = sum(f1_w[i] * c**(i + 1) * ns[i] for i in range(6))
        rhs = (D*(c*T*Jf1 + (s - 2)*n0 + (1 - c*T)*kappa*f1) - 2*T*n0 - (2*(s - 3) + beta)*ns[0]) * c
    assert sp.expand(lhs - rhs.subs(n0, theta_of_f)) == 0, j
print('[X] the six scalar rows of bb/README.md (with theta = n0 the reconstructed moment) re-derived')

# 4. II-beta opening moments.
def opening(kk, xx, uv):
    F = [None] + [kk**j - kk**3 * (6*kk**2 - 15*kk + 10) for j in range(1, 7)]
    A = [None, sp.Integer(1)]; P = [None, sp.Integer(0)]
    for j in range(1, 6):
        A.append(xx * A[j]); P.append(xx * P[j] + F[j])
    q4 = t * (t - 1) * (t - sp.Rational(1, 2)) * (t - kk)
    J2 = sp.Poly(sp.expand(J(J(q4))), t)
    co = [J2.coeff_monomial(t**i) for i in range(7)]
    e = sp.expand(sum(A[i] * co[i] for i in range(1, 7)))
    p = sp.expand(sum(P[i] * co[i] for i in range(1, 7)))
    if uv is None:
        uu, vv = p, -e
    else:
        uu, vv = uv
    n = [sp.expand(uu * A[j] + vv * P[j]) for j in range(1, 7)]
    return n, e, p, F

n_ord, e_ord, p_ord, F = opening(k, X, None)
print('e =', sp.factor(e_ord)); print('p =', sp.factor(p_ord))
data = json.load(open(sys.argv[1]))
iib = [o for o in data['opening'] if o['state'] == 'IIb']
a_, b_ = sp.symbols('a b')
def parse(sv):
    return sp.sympify(sv.replace('^', '**'), locals={'a': a_, 'b': b_})
def proportional(u1, u2):
    i = next(i for i in range(len(u1)) if sp.expand(u1[i]) != 0)
    return all(sp.expand(u1[i] * u2[j] - u1[j] * u2[i]) == 0 for i in range(len(u1)) for j in range(len(u1))) and sp.expand(u2[i]) != 0
ordj = [parse(v).subs({a_: k, b_: X}) for v in iib[0]['n1_to_n6']]
assert proportional(n_ord, ordj)
print('[X] ordinary II-beta moments n_j = p A_j - e P_j agree with systems.json up to a constant factor')

# 5. Exceptional list: common zeros of e, p.
res = sp.factor_list(sp.resultant(e_ord, p_ord, X))
print('Res_X(e, p) factors:', [(sp.factor(f_), m_) for f_, m_ in res[1]])
for kk_, xx_ in [(sp.Rational(3, 2), 2), (sp.Rational(5, 6), 0)]:
    assert e_ord.subs({k: kk_, X: xx_}) == 0 and p_ord.subs({k: kk_, X: xx_}) == 0
quad = 9*k**2 - 23*k + 15
assert sp.rem(sp.expand(e_ord.subs(X, 5 - 3*k)), quad, k) == 0 and sp.rem(sp.expand(p_ord.subs(X, 5 - 3*k)), quad, k) == 0
print('[X] (3/2,2), (5/6,0), (k,5-3k) with 9k^2-23k+15=0 are common zeros of e and p')
# full common-zero list: gcd in X of e, p over each root field of Res_X(e, p)
for fac, _ in res[1]:
    fk = sp.Poly(fac, k)
    if fk.degree() == 1:
        k0 = sp.solve(fac, k)[0]
        g_ = sp.gcd(sp.Poly(e_ord.subs(k, k0), X), sp.Poly(p_ord.subs(k, k0), X))
        print('  k =', k0, ': gcd_X(e, p) =', g_.as_expr())
    else:
        assert sp.expand(fac - (9*k**2 - 23*k + 15)) == 0
        kq = (23 + sp.sqrt(-11)) / 18
        assert sp.expand(fac.subs(k, kq)) == 0
        dom = sp.QQ.algebraic_field(sp.sqrt(-11))
        g_ = sp.gcd(sp.Poly(sp.expand(e_ord.subs(k, kq)), X, domain=dom), sp.Poly(sp.expand(p_ord.subs(k, kq)), X, domain=dom))
        g_ = g_.monic()
        print('  k = (23 + sqrt(-11))/18 (conjugate by symmetry): gcd_X(e, p) =', g_.as_expr())
        assert g_.degree() == 1 and sp.simplify(-g_.all_coeffs()[1] - (5 - 3*kq)) == 0

# exceptional charts: compare n_j with systems.json (chart aA + P, i.e. [u:v] = [b:1], a = k)
for o in iib[1:]:
    zero = parse(o['zero'][0])
    xx = {'2*a - 3': sp.Integer(2), '6*a - 5': sp.Integer(0), '9*a^2 - 23*a + 15': 5 - 3*a_}[o['zero'][0]]
    uv = (b_, 1) if o['chart'] == 'affine' else (1, b_)
    n_exc, e_x, p_x, _ = opening(a_, xx, uv)
    assert sp.rem(e_x, zero, a_) == 0 and sp.rem(p_x, zero, a_) == 0
    js = [parse(v) for v in o['n1_to_n6']]
    assert all(sp.rem(sp.expand(n_exc[i] - js[i]), zero, a_) == 0 for i in range(6)), o['zero']
print('[X] the six exceptional chart moment rows agree exactly with systems.json (modulo the defining polynomial)')

# opening-rank content r and quartic vector q: three rows F, N, NJ on V_5, first four columns.
Fr = [F[j] for j in range(1, 6)]
Nr = [n_ord[j - 1] for j in range(1, 6)]
NJ = [n_ord[j] / (j + 1) for j in range(1, 6)]
S = sp.Matrix([Fr, Nr, NJ])
S4 = S[:, :4]
cof = [(-1)**i * S4[:, [jj for jj in range(4) if jj != i]].det() for i in range(4)]
cof = [sp.expand(v) for v in cof]
gc = sp.factor(sp.gcd_list(cof))
print('opening rank content r (up to constant):', gc)
qv = [sp.factor(sp.cancel(v / gc)) for v in cof]
qj = [parse(v).subs({a_: k, b_: X}) for v in iib[0]['nonzero_vector']]
assert proportional(qv, qj)
print('[X] quartic vector q agrees with systems.json nonzero_vector up to a constant factor')
for v in iib[0]['nonzero']:
    print('systems.json nonzero:', sp.factor(parse(v).subs({a_: k, b_: X})))
# kernel check: S kills h = (t - X) q4 coefficients and q (padded)
q4 = t*(t-1)*(t-sp.Rational(1, 2))*(t-k)
h = sp.Poly(sp.expand((t - X)*q4), t)
hv = sp.Matrix([h.coeff_monomial(t**i) for i in range(1, 6)])
assert all(sp.expand(v) == 0 for v in S * hv)
qq = sp.Matrix(cof + [0])
assert all(sp.expand(v) == 0 for v in S * qq)
print('[X] the three opening rows kill h = (t - X) q4 and the cofactor vector')
# print constants for the Julia code
print('CONST theta_w', theta_w)
print('CONST jf1_w', jf1_w)
print('CONST f1_w', f1_w)
print('CONST n_ord', [str(v) for v in n_ord])
print('CONST e', str(e_ord))
print('CONST r', str(gc))
print('CONST q', [str(sp.expand(sp.cancel(v / gc))) for v in cof])
