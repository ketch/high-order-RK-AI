"""Claim 2: symbolic checks of the identities used in the direct invertibility proof of the derivative pairing.

Notation (cgpt/order14-24/README.md Sections 1, 9): B(f,g) = int_0^1 f(t) g(1-t) dt; J = integration from 0;
V_k = polynomials of degree <= k vanishing at 0; K = t - 27t^2 + ... + 429t^7; kappa = B(K,1);
H(a,d) = B(a',d) - kappa a'(0) d'(0);  D_lam a = (t-lam) a' + lam a'(0) K'.
All checks exact (sympy, rational arithmetic, generic symbolic coefficients).
"""
import sympy as sp

t, s, lam, mu, alpha, beta = sp.symbols("t s lam mu alpha beta")
K = t - 27*t**2 + 225*t**3 - 825*t**4 + 1485*t**5 - 1287*t**6 + 429*t**7


def B(f, g):
    return sp.integrate(sp.expand(f * g.subs(t, 1 - t)), (t, 0, 1))


def J(f):
    return sp.integrate(f, (t, 0, t))


def d(f):
    return sp.diff(f, t)


def at0(f):
    return f.subs(t, 0)


ok = True


def check(name, expr):
    global ok
    z = sp.simplify(sp.expand(expr)) == 0
    print(("PASS " if z else "FAIL ") + name)
    ok &= z


# 1. beta integral and K
for i in range(0, 8):
    for j in range(0, 8):
        assert B(t**i, t**j) == sp.factorial(i) * sp.factorial(j) / sp.factorial(i + j + 1)
print("PASS B(t^i,t^j) = i!j!/(i+j+1)!, 0 <= i,j <= 7")
check("K'(0) = 1", at0(d(K)) - 1)
check("K(1) = 1", K.subs(t, 1) - 1)
for j in range(1, 7):
    check(f"B(K, t^{j}) = 0", B(K, t**j))
kappa = B(K, sp.Integer(1))
check("kappa = B(K,1) = 1/56", kappa - sp.Rational(1, 56))

# 2. generic elements of V_6
A = sp.symbols("a1:7"); Dc = sp.symbols("d1:7"); G = sp.symbols("g1:7")
a = sum(A[i] * t**(i + 1) for i in range(6))
dd = sum(Dc[i] * t**(i + 1) for i in range(6))
g = sum(G[i] * t**(i + 1) for i in range(6))


def H(x, y):
    return B(d(x), y) - kappa * at0(d(x)) * at0(d(y))


check("B symmetric", B(a, dd) - B(dd, a))
check("B(a',d) = B(a,d')  (a(0)=d(0)=0)", B(d(a), dd) - B(a, d(dd)))
check("B(Ja,d) = B(a,Jd)", B(J(a), dd) - B(a, J(dd)))
check("B(a,td) = B(a,d) - B(ta,d)", B(a, t*dd) - B(a, dd) + B(t*a, dd))
check("B(K',g) = kappa g'(0) for g in V_6", B(d(K), g) - kappa * at0(d(g)))
# node identities: B(D_lam a, d) = B(ta',d) - lam H(a,d);  B(a, D_mu d) = B(a,td') - mu H(a,d)
Dl = (t - lam) * d(a) + lam * at0(d(a)) * d(K)
Dm = (t - mu) * d(dd) + mu * at0(d(dd)) * d(K)
check("B(D_lam a, d) = B(ta',d) - lam H(a,d)", B(Dl, dd) - (B(t*d(a), dd) - lam * H(a, dd)))
check("B(a, D_mu d) = B(a,td') - mu H(a,d)", B(a, Dm) - (B(a, t*d(dd)) - mu * H(a, dd)))
# integration by parts behind the four-entry identity
check("B(ta',d) + B(a,td') = B(a',d) - B(a,d)", B(t*d(a), dd) + B(a, t*d(dd)) - B(d(a), dd) + B(a, dd))
# hence, with B(a,d) = 0, B(ta',d) = lam H, B(a,td') = mu H:
#   (1 - lam - mu) H(a,d) = -kappa a'(0) d'(0); the bilinear form H - H(L.,.) - H(.,L'.) = -kappa a'(0)d'(0)
expr = (B(t*d(a), dd) + B(a, t*d(dd))) - (H(a, dd) + kappa*at0(d(a))*at0(d(dd))) + B(a, dd)
check("T(a,d) + T'(a,d) = H(a,d) + kappa a'(0)d'(0) - B(a,d)", expr)
# the two displayed integration-by-parts identities of the simplification
check("B(ta',g) = B(a',g) - B(a,tg') - B(a,g)", B(t*d(a), g) - (B(d(a), g) - B(a, t*d(g)) - B(a, g)))
check("B(ta',Jg) = B(a,(1-t)g - Jg)", B(t*d(a), J(g)) - B(a, (1 - t)*g - J(g)))
check("B(a,(1-t)g - Jg) = B(ta,g) - B(Ja,g)  (so it vanishes by the mutual moments)",
      B(a, (1 - t)*g - J(g)) - (B(t*a, g) - B(J(a), g)))
check("B(a',Jg) = B(a,g) when a(0) = 0", B(d(a), J(g)) - B(a, g))
# the identities also hold without a(0) = 0 for the J one (boundary term carries t); with a constant term:
a0 = sp.Symbol("a0")
check("B(ta',Jg) = B(a,(1-t)g - Jg) also with a(0) != 0", B(t*d(a + a0), J(g)) - B(a + a0, (1 - t)*g - J(g)))
# degrees: a in V_6 with a'(0) = 0 => a' in V_5 subset V_6 and t a' in V_6
print("PASS degree bookkeeping: deg a' <= 5, a'(0)=0 => a' in V_5; deg t a' <= 6, (t a')(0) = 0 => t a' in V_6")

# 3. polynomial lemma: a in V_6, a != 0, a'(0) = 0, t a' = alpha a + beta a'  =>  beta = 0 and a monomial
for m in range(2, 7):
    cs = sp.symbols(f"c{m}:7")
    am = sum(cs[i] * t**(m + i) for i in range(len(cs)))   # lowest possible degree m, c_m != 0
    eqs = sp.Poly(sp.expand(t*d(am) - alpha*am - beta*d(am)), t).all_coeffs()
    sol = sp.solve(eqs + [cs[0] - 1], list(cs) + [alpha, beta], dict=True)
    mono = all(sl[beta] == 0 and all(sl[c] == 0 for c in cs[1:]) for sl in sol) and len(sol) == 1
    print(("PASS " if mono else "FAIL ") + f"lowest degree {m}: solutions {sol}")
    ok &= mono

# 4. remark: a plane U = <t^(m-1), t^m> already violates the four-column independence behind the annihilator
#    identity (README Sec. 9, with the roles of the ends exchanged): J t^(m-1) = t^m/m lies in U, so the four
#    polynomials of U and JU span at most three dimensions (modulo K as well, since K has a linear term).
def coeffrows(polys):
    return sp.Matrix([[sp.Poly(x, t).coeff_monomial(t**k) for k in range(1, 8)] for x in polys])


for m in range(2, 7):
    U = [t**(m - 1), t**m]
    r = coeffrows(U + [J(u) for u in U]).rank()
    rK = coeffrows(U + [J(u) for u in U] + [K]).rank()
    print(f"remark m={m}: rank of U+JU = {r}, with K adjoined = {rK} (independence modulo K needs 4 and 5)")
    ok &= (r == 3)

print("ALL OK" if ok else "SOME CHECK FAILED")
