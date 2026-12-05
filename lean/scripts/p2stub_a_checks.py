"""Exact checks of the part-a stub statements (Phase II stub agent S-a, 2026-12-05).

Checks, with literal integrals (sympy) for L_n(f) = int_0^1 f (1-t)^n/n! dt:
  1. Pnu_orth (Hankel.lean): sum_k Pc_k catMom(nu, i+k+1) = 0 for i < 3, nu = 0..8
  2. Pnu_momR: the same sum with momR nu q (k+1) for deg q <= 2 (generic q)
  3. Lmom_one_sub_pow_mul: L_n((1-t)^j g) = (n+j)!/n! L_{n+j}(g)
  4. Lmom_X_sub_C_mul: L_N((t-c)h) = (1-c) L_N h - (N+1) L_{N+1} h
  5. momR_peel with peelPoly: momR n q (k+1)/(k+1) = momR (n+1) (peelPoly n q) k; deg, nonzero
  6. polyJ_iter_X_mul: J^j(t f) = t J^j f - j J^{j+1} f
  7. Lmom_polyJ_X and Lmom_polyJ_iter
  8. momR_eq_sum_coeff
"""
import sympy as sp
import random

t, c = sp.symbols('t c')
fails = 0


def L(n, f):
    return sp.integrate(sp.expand(f * (1 - t) ** n / sp.factorial(n)), (t, 0, 1))


def catMom(n, k):
    return sp.factorial(k) / sp.factorial(n + k + 1)


def J(f):
    return sp.integrate(f, (t, 0, t))


def check(name, cond):
    global fails
    if not cond:
        fails += 1
        print("FAIL", name)


random.seed(1)
# 1, 2
for nu in range(0, 9):
    P = [-24, 36 * (nu + 5), -12 * (nu + 5) * (nu + 6), (nu + 5) * (nu + 6) * (nu + 7)]
    for i in range(3):
        check(f"Pnu_orth nu={nu} i={i}", sum(P[k] * catMom(nu, i + k + 1) for k in range(4)) == 0)
    q0, q1, q2 = sp.symbols('q0 q1 q2')
    q = q0 + q1 * t + q2 * t ** 2
    mom = lambda k: L(nu, q * t ** k)
    check(f"Pnu_momR nu={nu}", sp.simplify(sum(P[k] * mom(k + 1) for k in range(4))) == 0)
    # also Pnu(x) as stated in Lean: (nu+5)(nu+6)(nu+7) x^3 - 12 (nu+5)(nu+6) x^2 + 36 (nu+5) x - 24
print("1,2 done")
# 3, 4
for n in range(0, 4):
    for j in range(0, 4):
        g = sum(sp.Rational(random.randint(-5, 5)) * t ** i for i in range(4))
        check(f"one_sub_pow n={n} j={j}",
              sp.simplify(L(n, (1 - t) ** j * g) - sp.factorial(n + j) / sp.factorial(n) * L(n + j, g)) == 0)
    h = sum(sp.Rational(random.randint(-5, 5)) * t ** i for i in range(4))
    check(f"X_sub_C n={n}", sp.simplify(L(n, (t - c) * h) - ((1 - c) * L(n, h) - (n + 1) * L(n + 1, h))) == 0)
print("3,4 done")


# 5 peelPoly
def peelPoly(n, q):
    qp = sp.Poly(q, t)
    d = qp.degree() if q != 0 else 0
    qc = sp.Poly(sp.expand(q.subs(t, 1 - t)), t)
    s = 0
    for j in range(d + 1):
        s += qc.coeff_monomial(t ** j) * sp.Rational(n + 1, n + j + 1) * t ** j
    return sp.expand(s.subs(t, 1 - t))


for n in range(0, 4):
    for _ in range(3):
        q = sum(sp.Rational(random.randint(-5, 5)) * t ** i for i in range(4))
        if q == 0:
            continue
        qq = peelPoly(n, q)
        for k in range(0, 5):
            check(f"momR_peel n={n} k={k}", sp.simplify(L(n, q * t ** (k + 1)) / (k + 1) - L(n + 1, qq * t ** k)) == 0)
        check("peelPoly deg", sp.Poly(qq, t).degree() <= sp.Poly(q, t).degree())
        check("peelPoly ne 0", qq != 0)
print("5 done")
# 6, 7
for _ in range(3):
    f = sum(sp.Rational(random.randint(-5, 5)) * t ** i for i in range(4))
    for j in range(0, 4):
        Jj = f
        for _ in range(j):
            Jj = J(Jj)
        Jj1 = J(Jj)
        tf = t * f
        for _ in range(j):
            tf = J(tf)
        check(f"polyJ_iter_X_mul j={j}", sp.expand(tf - (t * Jj - j * Jj1)) == 0)
        for n in range(0, 3):
            check(f"Lmom_polyJ_X n={n} j={j}", sp.simplify(L(n, tf) - (L(n, Jj) - (n + j + 1) * L(n, Jj1))) == 0)
            check(f"Lmom_polyJ_iter n={n} j={j}", sp.simplify(L(n, Jj) - L(n + j, f)) == 0)
print("6,7 done")
# 8
for nu in range(0, 3):
    q = sum(sp.Rational(random.randint(-5, 5)) * t ** i for i in range(3))
    d = 4
    qp = sp.Poly(q, t)
    for k in range(4):
        rhs = sum(qp.coeff_monomial(t ** i) * catMom(nu, k + i) for i in range(d + 1))
        check(f"momR_eq_sum_coeff nu={nu} k={k}", sp.simplify(L(nu, q * t ** k) - rhs) == 0)
print("8 done")
print("FAILURES:", fails)
