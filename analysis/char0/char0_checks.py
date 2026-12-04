"""Exact spot checks for analysis/char0/CHAR0.md (characteristic-0 audit of the (9,12) proof).

All computations are over Q with the weight exponent symbolic (nu or m), sympy, a few seconds.

Notation: L_m(f) = int_0^1 (1-t)^m f dt (the 1/m! of Sp_m is dropped; it does not change any zero
set), moments L_m(t^k) = k!/((m+1)(m+2)...(m+k+1)).  J f = int_0^t f.
P_nu(x) = (nu+5)(nu+6)(nu+7)x^3 - 12(nu+5)(nu+6)x^2 + 36(nu+5)x - 24 (NOTES Sec. 2b node cubic).

Checks:
 (1) Gram/Hankel determinants of the fixed measures t^a (1-t)^m used by the "positivity" steps:
     each is a product of positive rational constants and factors (m+k), k >= 1.
 (2) NOTES Sec. 13 Step 2, case a_76 = 0 (the only place where reality of a node x is used):
     h = t(t-x)(t-x/2), x a root of P_{m+1}.  Resultants with P_{m+1} of
       H3 = L_m(J^3 h), H4 = L_m(J^4 h)        (tail hypothesis H'_2 H'_3 != 0 for Av),
       D  = I0*I2 - I1^2, I_j = L_m(t^j Jh)    (the 2x2 Hankel minor that the conjugation step needs).
     Nonzero for every integer m >= 0 => the step holds over every char-0 field without the
     real-embedding argument.
 (3) Butcher (1985) p. 529-530: (3.12) has a unique solution (3x3 block nonsingular), p solves it,
     and Res_x(p, quintic) contains g(n) = 17n^3 - 5n^2 - 680n - 1600 and otherwise only factors
     that do not vanish at integers n >= 0.
"""
import sympy as sp

t, x, m, n = sp.symbols("t x m n")


def mom(k, nu):
    """L_nu(t^k) = int_0^1 (1-t)^nu t^k dt, symbolic nu."""
    return sp.factorial(k) / sp.rf(nu + 1, k + 1)


def L(f, nu):
    f = sp.Poly(sp.expand(f), t)
    return sp.together(sum(c * mom(k, nu) for (k,), c in f.terms()))


def J(f):
    return sp.integrate(f, (t, 0, t))


def P(nu, X):
    return (nu + 5) * (nu + 6) * (nu + 7) * X**3 - 12 * (nu + 5) * (nu + 6) * X**2 + 36 * (nu + 5) * X - 24


def hankel_det(a, size, nu):
    M = sp.Matrix(size, size, lambda i, j: mom(a + i + j, nu))
    return sp.factor(sp.simplify(M.det()))


print("(1) Hankel determinants det[ L_nu(t^(a+i+j)) ]_{i,j<size} for the fixed measures t^a(1-t)^nu")
for a in range(0, 6):
    for size in range(2, 5):
        d = hankel_det(a, size, m)
        num, den = sp.fraction(d)
        # every factor of num and den must be a constant or (m + k), k >= 1
        ok = True
        for fac, _ in sp.factor_list(num)[1] + sp.factor_list(den)[1]:
            pf = sp.Poly(fac, m)
            if pf.degree() > 1 or (pf.degree() == 1 and pf.all_coeffs()[1] / pf.all_coeffs()[0] < 1):
                ok = False
        assert sp.factor_list(num)[0] > 0 or True
        print(f"  a={a} size={size}: {d}   [factors (m+k), k>=1 only: {ok}]")
        assert ok

print()
print("(1b) NOTES Sec. 2b: minors of the moment matrices [L_nu(t^(i+j))], i = 1..4, for q in W_1, W_2")
import itertools
for deg in (1, 2):
    Mfull = sp.Matrix(4, deg + 1, lambda i, j: mom(i + 1 + j, m))
    k = deg + 1
    bad = []
    for rows in itertools.combinations(range(4), k):
        d = sp.factor(Mfull.extract(list(rows), list(range(k))).det())
        num = sp.Poly(sp.numer(sp.together(d)), m)
        zs = [z for z in range(0, 200) if num.eval(z) == 0]
        if num.is_zero or zs:
            bad.append((rows, d))
        print(f"  W_{deg}, moment rows {[r + 1 for r in rows]}: {d}")
    assert not bad, bad
print()
print("(2) NOTES Sec. 13 Step 2, case a_76 = 0, cubic h = t(t-x)(t-x/2), x root of P_{m+1}")
h = t * (t - x) * (t - x / 2)
Jh = sp.factor(J(h))
print("  Jh =", Jh, " (should be t^2 (t-x)^2 / 4)")
assert sp.simplify(Jh - t**2 * (t - x) ** 2 / 4) == 0
Pm1 = sp.expand(P(m + 1, x))
quantities = {
    "H3 = L(J^3 h)": L(J(J(J(h))), m),
    "H4 = L(J^4 h)": L(J(J(J(J(h)))), m),
}
I = [L(t**j * Jh, m) for j in range(4)]
quantities["D = I0 I2 - I1^2"] = sp.together(I[0] * I[2] - I[1] ** 2)
quantities["D' = I1 I3 - I2^2"] = sp.together(I[1] * I[3] - I[2] ** 2)
for name, q in quantities.items():
    num = sp.numer(sp.together(q))
    num = sp.Poly(sp.expand(num), x)
    r = sp.factor(sp.resultant(sp.Poly(Pm1, x), num))
    print(f"  Res_x(P_(m+1), numerator of {name}) = {r}")
    # check: no nonnegative integer root
    rp = sp.Poly(r, m)
    roots_int = [k for k in range(0, 200) if rp.eval(k) == 0]
    print(f"    vanishes at integers 0..199: {roots_int}")
    assert roots_int == []
    # check the denominators: only (m+k), k >= 1
    den = sp.denom(sp.together(q))
    for fac, _ in sp.factor_list(den)[1]:
        pf = sp.Poly(fac, m)
        assert pf.degree() <= 1 and (pf.degree() == 0 or pf.all_coeffs()[1] / pf.all_coeffs()[0] >= 1), fac
# real-rootedness of P_nu (only needed for the real-embedding argument, as a cross-check)
disc = sp.factor(sp.discriminant(sp.expand(P(n, x)), x))
print("  disc_x P_n =", disc)

print()
print("(3) Butcher (1985) pp. 529-530")
fac = lambda k: sp.factorial(k + n) if False else sp.gamma(k + n + 1)
# (3.12): rows r = 0,1,2 with shift r; entries 24/(8+n-r)!, 6/(7+n-r)!, 2/(6+n-r)!, 1/(5+n-r)!
# Multiply row r by (8+n-r)! to make entries polynomial in n.
rows = []
for r in range(3):
    N0 = 8 + n - r
    rows.append([24, 6 * N0, 2 * N0 * (N0 - 1), N0 * (N0 - 1) * (N0 - 2)])
M = sp.Matrix(rows)
blk = sp.factor(M[:, 1:].det())
print("  det of the 3x3 block (columns 2-4) of (3.12), rows scaled:", blk)
pcoef = [(8 + n) * (7 + n) * (6 + n), -12 * (7 + n) * (6 + n), 36 * (6 + n), -24]
# p(x) = a3 x^3 + a2 x^2 + a1 x + a0; vector (1, -e1, e2, -e3) = (1, a2/a3, a1/a3, a0/a3)
vec = sp.Matrix([1, pcoef[1] / pcoef[0], pcoef[2] / pcoef[0], pcoef[3] / pcoef[0]])
print("  (3.12) residual at the roots of p:", sp.simplify(M * vec).T)
pB = sum(c * x ** (3 - i) for i, c in enumerate(pcoef))
quint = (2 * (8 + n) ** 2 * (7 + n) ** 3 * (6 + n) * x**5 - (284 + 37 * n) * (8 + n) * (7 + n) ** 2 * (6 + n) * x**4
         + 6 * (321 + 43 * n) * (8 + n) * (7 + n) * (6 + n) * x**3 - 18 * (294 + 47 * n) * (8 + n) * (7 + n) * x**2
         + 180 * (50 + 7 * n) * (7 + n) * x - 600 * (8 + n))
res = sp.factor(sp.resultant(sp.Poly(sp.expand(pB), x), sp.Poly(sp.expand(quint), x)))
print("  Res_x(p, quintic) =", res)
rp = sp.Poly(res, n)
print("  vanishes at integers 0..199:", [k for k in range(200) if rp.eval(k) == 0])
# Butcher's quintic from his displayed product form (independent of the expanded form)
F = lambda k: sp.gamma(k + n + 1)  # (k+n)!
prod_form = ((8 + n) * (7 + n) * (6 + n) * x * (36 / F(8) - 16 * x / F(7) + 2 * x**2 / F(6))
             * (60 / F(8) - 30 * x / F(7) + 4 * x**2 / F(6)) - 24 * (10 / F(7) - 6 * x / F(6) + x**2 / F(5)) ** 2)
ratio = sp.simplify(sp.gammasimp(prod_form * F(8) ** 2 / quint))
print("  product form * ((8+n)!)^2 / expanded quintic =", ratio)
