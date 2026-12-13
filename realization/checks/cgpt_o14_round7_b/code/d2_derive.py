# Checker B, round 7: own derivation of the regular source rows and their scale-zero limit, and of the
# scaled pairing identities used for the order of tau at c = 0.
# f in V_6 with moments m_j(f) = B(Jf, t^j) = c^j n_j (j = 1..6), u = D_z f + s f, z = 1 - cT, y = 1 - cD,
# E = (D_y + 1) u - beta f.  rho_j := m_j(E) / c^j.
import sympy as sp
from math import factorial

def Bmon(i, j):
    return sp.Rational(factorial(i) * factorial(j), factorial(i + j + 1))
def B(f, g):
    return sp.expand(sum(f[i] * g[j] * Bmon(i, j) for i in range(len(f)) for j in range(len(g)) if f[i] != 0 and g[j] != 0))
def J(f):
    out = [0] * (len(f) + 1)
    for i, a in enumerate(f):
        out[i + 1] = a / sp.Integer(i + 1)
    return out
def der(f):
    return [sp.Integer(i) * f[i] for i in range(1, len(f))] + [0]
def mulT(f):
    return [0] + list(f)
def add(*fs):
    L = max(len(f) for f in fs)
    return [sp.expand(sum((f[i] if i < len(f) else 0) for f in fs)) for i in range(L)]
def scal(a, f):
    return [sp.expand(a * x) for x in f]
K = [0, 1, -27, 225, -825, 1485, -1287, 429]
Kp = der(K)
def Dop(z, f):
    fp = der(f)
    return add(mulT(fp), scal(-z, fp), scal(z * fp[0], Kp))
def mom(f, j):
    return B(J(f), [0] * j + [1])

c, D, T, s, beta = sp.symbols("c D T s beta")
n = sp.symbols("n1:7")
M = sp.Matrix(6, 6, lambda j, i: mom([0] * (i + 1) + [1], j + 1))
fc = list(M.inv() * sp.Matrix([c**(j + 1) * n[j] for j in range(6)]))
f = [0] + [sp.expand(a) for a in fc]
for j in range(6):
    assert sp.expand(mom(f, j + 1) - c**(j + 1) * n[j]) == 0
theta = sp.expand(mom(f, 0))            # n_0 = m_0(f) (c^0)
y, z = 1 - c * D, 1 - c * T
u = add(Dop(z, f), scal(s, f))
E = add(Dop(y, u), u, scal(-beta, f))
assert E[0] == 0 and all(sp.expand(a) == 0 for a in E[7:])
rho = {}
for j in range(1, 7):
    r = sp.cancel(mom(E, j) / c**j)
    assert sp.denom(sp.together(r)) == 1 or sp.Poly(sp.denom(sp.together(r)), c).degree() == 0
    rho[j] = sp.expand(r)
    print(f"[X] rho_{j} = m_{j}(E)/c^{j} is a polynomial in c of degree {sp.Poly(rho[j], c).degree()}")
# the recurrence form (README round 7): r_j = j T n_{j-1} + (s-2-j) n_j, r_0 = cT Jf(1) + (s-2) theta + (1-cT) f_1/56,
# 0 = j D r_{j-1} - (j+1) r_j - beta n_j.  Compare with rho_j up to a constant factor.
nn = {0: theta}
nn.update({j: n[j - 1] for j in range(1, 7)})
Jf1 = sp.expand(sum(J(f)))            # Jf(1)
f1 = f[1]
r0 = sp.expand(c * T * Jf1 + (s - 2) * theta + (1 - c * T) * f1 / 56)
rr = {0: r0}
for j in range(1, 7):
    rr[j] = sp.expand(j * T * nn[j - 1] + (s - 2 - j) * nn[j])
for j in range(1, 7):
    rec = sp.expand(j * D * rr[j - 1] - (j + 1) * rr[j] - beta * nn[j])
    ratio = sp.cancel(rho[j] / rec)
    print(f"[X] rho_{j} / (j D r_(j-1) - (j+1) r_j - beta n_j) = {ratio}")
# moments of u: m_j(u) = c^j r_j for j >= 1 and m_0(u) = r_0
for j in range(0, 7):
    print(f"[X] m_{j}(u) = c^{j} r_{j}:", sp.expand(mom(u, j) - c**j * rr[j]) == 0)
# scale zero
print("theta at c = 0:", theta.subs(c, 0), "; r_0 at c = 0:", r0.subs(c, 0))
for j in range(1, 7):
    print(f"rho_{j} at c = 0:", sp.factor(rho[j].subs(c, 0)))
# derivative in c at c = 0 when n_1 = 0
print("d rho_j/dc at c=0 with n1 = 0:", [sp.factor(sp.diff(rho[j], c).subs(c, 0).subs(n[0], 0)) for j in range(1, 7)])
# scaled pairing identities: for a in V_7 with a(0) = 0: B(a, t^k) = k B(Ja, t^(k-1)) (k >= 1)
a = [0] + list(sp.symbols("a1:8"))
for kk in range(1, 8):
    assert sp.expand(B(a, [0] * kk + [1]) - kk * B(J(a), [0] * (kk - 1) + [1])) == 0
print("[X] B(a, t^k) = k B(Ja, t^(k-1)), k = 1..7, for a in span(t..t^7)")
# H-row: B(g', a) - kappa g'(0) a'(0) for g = t^j; T-row: B(t g', a)
kappa = B(K, [1])
print("kappa =", kappa)
for j in range(1, 7):
    g = [0] * j + [1]
    Hj = sp.expand(B(der(g), f) - kappa * der(g)[0] * f[1])
    Tj = sp.expand(B(mulT(der(g)), f))
    if j >= 2:
        assert sp.expand(Hj - j * (j - 1) * c**(j - 2) * nn[j - 2]) == 0
    else:
        assert sp.expand(Hj - (Jf1 - f1 / 56)) == 0
    assert sp.expand(Tj - j * j * c**(j - 1) * nn[j - 1]) == 0
print("[X] for g = t^j: H(g,f) = j(j-1) c^(j-2) n_(j-2) (j>=2), H(t,f) = Jf(1) - f_1/56; T(g,f) = j^2 c^(j-1) n_(j-1)")
print("[X] valuations: Jf(1) and f_1 are O(c):", sp.expand(Jf1.subs(c, 0)) == 0, sp.expand(f1.subs(c, 0)) == 0)
# same identities for u
for j in range(1, 7):
    g = [0] * j + [1]
    Hj = sp.expand(B(der(g), u) - kappa * der(g)[0] * u[1])
    Tj = sp.expand(B(mulT(der(g)), u))
    if j >= 2:
        assert sp.expand(Hj - j * (j - 1) * c**(j - 2) * rr[j - 2]) == 0
    else:
        assert sp.expand(Hj - (sum(J(u)) - u[1] / 56)) == 0
    assert sp.expand(Tj - j * j * c**(j - 1) * rr[j - 1]) == 0
print("[X] the same identities hold for u with r_j; Ju(1), u_1 at c=0:", sp.expand(sum(J(u)).subs(c, 0)), sp.expand(u[1].subs(c, 0)))
# kernel rows: B(f, t^k) = k c^(k-1) n_(k-1); B(Jf, t^k) = c^k n_k
for kk in range(1, 7):
    assert sp.expand(B(f, [0] * kk + [1]) - kk * c**(kk - 1) * nn[kk - 1]) == 0
    assert sp.expand(B(u, [0] * kk + [1]) - kk * c**(kk - 1) * rr[kk - 1]) == 0
print("[X] B(f, t^k) = k c^(k-1) n_(k-1), B(u, t^k) = k c^(k-1) r_(k-1)")
# coefficients for theta and the c-expansion
print("theta =", sp.collect(theta, c))
print("f_1 =", sp.collect(sp.expand(f1), c))
print("Jf(1) =", sp.collect(Jf1, c))
# second derivative in c at c = 0 when n_1 = n_2 = 0 (structural reason why the third group's arcs vary at order >= 3)
print("d^2 rho_j/dc^2 at c=0 with n1 = n2 = 0:", [sp.factor(sp.diff(rho[j], c, 2).subs(c, 0).subs({n[0]: 0, n[1]: 0})) for j in range(1, 7)])
# with n1 = 0 at c = 0 the c-expansion of theta, f_1, Jf(1) along an arc V0 + O(c^2) starts at c^2; with n1 = n2 = 0 and
# V0 + O(c^3) at c^3 (read off the displayed expansions: each term is c^j n_j)
