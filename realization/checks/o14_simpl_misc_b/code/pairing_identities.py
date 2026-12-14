"""Claim 2: symbolic check of the identities used in the direct invertibility proof of the derivative pairing
H(a, d) = B(a', d) - kappa a'(0) d'(0)   (README Section 9 notation).

Definitions (README Section 1): B(f, g) = int_0^1 f(t) g(1-t) dt, each argument a polynomial in its own local time;
(Jf)(t) = int_0^t f; V_k = polynomials of degree <= k vanishing at 0; K = t - 27t^2 + ... + 429t^7 (end column);
kappa = B(K, 1). Node operator: D_lam a = (t - lam) a' + lam a'(0) K'.
All identities are checked for GENERIC a, g in V_6 (symbolic coefficients), exactly over Q(symbols).
Negative control: the same identities with the unreflected pairing int f g dt must fail.
usage: python3 pairing_identities.py
"""
import sympy as sp

t = sp.symbols('t')
A = sp.symbols('a1:7'); G = sp.symbols('g1:7')
lam, mu = sp.symbols('lam mu')
a = sum(A[i] * t**(i + 1) for i in range(6))
g = sum(G[i] * t**(i + 1) for i in range(6))
K = t - 27*t**2 + 225*t**3 - 825*t**4 + 1485*t**5 - 1287*t**6 + 429*t**7

def Brefl(f, h):
    return sp.expand(sp.integrate(sp.expand(f * h.subs(t, 1 - t)), (t, 0, 1)))
def Bplain(f, h):
    return sp.expand(sp.integrate(sp.expand(f * h), (t, 0, 1)))
def J(f):
    s = sp.symbols('s')
    return sp.expand(sp.integrate(f.subs(t, s), (s, 0, t)))
d = lambda f: sp.diff(f, t)
at0 = lambda f: f.subs(t, 0)

def run(B, label, expect_all=True):
    kappa = B(K, sp.Integer(1))
    H = lambda x, y: sp.expand(B(d(x), y) - kappa * at0(d(x)) * at0(d(y)))
    Dn = lambda x, nd: sp.expand((t - nd) * d(x) + nd * at0(d(x)) * d(K))
    checks = {
        'K kills V_6: B(K, t^j) = 0, j = 1..6': all(B(K, t**j) == 0 for j in range(1, 7)),
        "K'(0) = 1": at0(d(K)) == 1,
        'kappa = 1/56': kappa == sp.Rational(1, 56),
        'symmetry B(f, g) = B(g, f)': sp.expand(B(a, g) - B(g, a)) == 0,
        "B(a', g) = B(a, g')": sp.expand(B(d(a), g) - B(a, d(g))) == 0,
        'B(Ja, g) = B(a, Jg)': sp.expand(B(J(a), g) - B(a, J(g))) == 0,
        "B(K', g) = kappa g'(0)": sp.expand(B(d(K), g) - kappa * at0(d(g))) == 0,
        'B(ta, g) = B(a, (1-t) g)': sp.expand(B(t*a, g) - B(a, (1 - t)*g)) == 0,
        # the two displayed identities of the simplification
        "B(ta', g) = B(a', g) - B(a, tg') - B(a, g)":
            sp.expand(B(t*d(a), g) - (B(d(a), g) - B(a, t*d(g)) - B(a, g))) == 0,
        "B(ta', Jg) = B(a, (1-t) g - Jg)": sp.expand(B(t*d(a), J(g)) - B(a, (1 - t)*g - J(g))) == 0,
        # node identities: B(D_lam a, g) = B(ta', g) - lam H(a, g); B(a, D_mu g) = B(a, tg') - mu H(a, g)
        'B(D_lam a, g) = B(ta\', g) - lam H(a, g)':
            sp.expand(B(Dn(a, lam), g) - (B(t*d(a), g) - lam * H(a, g))) == 0,
        "B(a, D_mu g) = B(a, tg') - mu H(a, g)":
            sp.expand(B(a, Dn(g, mu)) - (B(a, t*d(g)) - mu * H(a, g))) == 0,
        # four-entry formula, before imposing the mutual moments:
        # B(D_lam a, g) + B(a, D_mu g) + B(a, g) = (1 - lam - mu) H(a, g) + kappa a'(0) g'(0)
        'four-entry identity':
            sp.expand(B(Dn(a, lam), g) + B(a, Dn(g, mu)) + B(a, g)
                      - ((1 - lam - mu) * H(a, g) + kappa * at0(d(a)) * at0(d(g)))) == 0,
        # B(tK', g) = kappa g'(0) (README Section 9, used in the singular case there)
        "B(tK', g) = kappa g'(0)": sp.expand(B(t*d(K), g) - kappa * at0(d(g))) == 0,
    }
    print(f'--- pairing: {label}')
    for k, v in checks.items():
        print(f'  {"ok  " if v else "FAIL"} {k}')
    return checks

good = run(Brefl, 'B(f, g) = int_0^1 f(t) g(1-t) dt (the README pairing)')
assert all(good.values())
bad = run(Bplain, 'NEGATIVE CONTROL: int_0^1 f(t) g(t) dt')
assert not bad["B(ta', Jg) = B(a, (1-t) g - Jg)"] and not bad['four-entry identity']

# The step "t a' = alpha a + beta a' with a(0) = a'(0) = 0 forces beta = 0 and a monomial":
# lowest power m >= 2 of a: [t^(m-1)] gives beta m a_m = 0; then j a_j = alpha a_j for all j.
al, be = sp.symbols('alpha beta')
sol_cases = []
for m in range(2, 7):
    aa = sum(A[i] * t**(i + 1) for i in range(m - 1, 6))      # lowest possible power t^m, a_m != 0
    eqs = sp.Poly(sp.expand(t*d(aa) - al*aa - be*d(aa)), t).all_coeffs()
    # coefficient of t^(m-1) is -beta*m*a_m: with a_m != 0, beta = 0
    low = sp.expand(t*d(aa) - al*aa - be*d(aa)).coeff(t, m - 1)
    assert sp.simplify(low + be * m * A[m - 1]) == 0
    sol_cases.append(m)
print('lowest-power step: coefficient of t^(m-1) is -beta*m*a_m for m =', sol_cases, '(so beta = 0)')
print('then (j - alpha) a_j = 0 for all j: a has one nonzero coefficient (characteristic 0)')
print('ALL IDENTITIES HOLD')
