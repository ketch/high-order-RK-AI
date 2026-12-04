"""Exact checks (sympy, symbolic n) of the scalar identities used in HAND.md Sec. 3 ((A*) main case).
L(f) = int_0^1 (1-t)^n/n! f, J f = int_0^t f. Checked for n = 0..6 (exact rationals) and d = 2, 3."""
import sympy as sp
t, s, u, z = sp.symbols('t s u z')
J = lambda f: sp.integrate(f.subs(t, s), (s, 0, t))
for n in range(7):
    L = lambda f: sp.integrate((1 - t)**n / sp.factorial(n) * f, (t, 0, 1))
    om = (1 - t)**n / sp.factorial(n)
    Js = lambda w: sp.integrate(w.subs(t, s), (s, t, 1))      # J* omega
    # delta1 = (A^T)^2 b - (1-C) A^T b/(n+2) has zero weight
    assert sp.simplify(Js(Js(om)) - (1 - t) * Js(om) / (n + 2)) == 0
    # delta = A^T b - (1-C) b/(n+1) has zero weight
    assert sp.simplify(Js(om) - (1 - t) * om / (n + 1)) == 0
    for d in (2, 3):
        h = t**d * (u + z * t)
        H = [sp.simplify(L(sp.Lambda(t, 0)(t) + (lambda f: [f := J(f) for _ in range(j)] and f or f)(h))) for j in range(5)]
        for j in range(5):
            Hj = sp.factorial(d) / sp.factorial(n + d + j + 1) * (u + (d + 1) * z / (n + d + j + 2))
            assert sp.simplify(H[j] - Hj) == 0, (n, d, j)
        g = J(J(h))
        # b^T A C A^2 v = L(J(t J^2 h)) = H_3 - (n+2) H_4 ;  b^T C A^2 v = L(t J^2 h) = H_2 - (n+1) H_3
        assert sp.simplify(L(J(t * g)) - (H[3] - (n + 2) * H[4])) == 0
        assert sp.simplify(L(t * g) - (H[2] - (n + 1) * H[3])) == 0
print("all identities hold for n = 0..6, d = 2, 3")
