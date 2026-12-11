"""Check A: symbolic checks of Lemma R and Proposition J of realization/erk_dirk_map/NOTES.md [X].

Normalized Riemann-Liouville functional on monomials: N^g_xi(t^j) = j! xi^j / Gamma(j+g+1)  (= xi^(-g) I^g_xi(t^j)).
(1) N^g(J t^j) = xi N^(g+1)(t^j) and N^g(t t^j) = xi (N^g(t^j) - g N^(g+1)(t^j))   (the identities of the proof).
(2) Independence of N^g and N^(g+1) on V_q = span(t, ..., t^q): fails exactly when N^g vanishes on V_q,
    i.e. g a negative integer <= -(q+1). In Lemma R (r nonzero on V_k, functional I^be, V_(k-1)) this is be = -k.
(3) Proposition J: solve the coefficient identities for e = 0, 1, 2 (e = 2 is not in the note).
"""
import sympy as sp

g, xi, j = sp.symbols("g xi j")
N = lambda gg, jj: sp.factorial(jj) * xi**jj / sp.gamma(jj + gg + 1)
for jj in range(0, 6):
    lhs1 = N(g, jj + 1) / (jj + 1)  # J t^j = t^(j+1)/(j+1)
    rhs1 = xi * N(g + 1, jj)
    lhs2 = N(g, jj + 1)
    rhs2 = xi * (N(g, jj) - g * N(g + 1, jj))
    assert sp.simplify(sp.gammasimp(lhs1 - rhs1)) == 0, jj
    assert sp.simplify(sp.gammasimp(lhs2 - rhs2)) == 0, jj
print("(1) identities hold for j = 0..5")

def Nv(gg, jj):  # entire in gg: 1/Gamma via rf
    return sp.factorial(jj) * xi**jj * sp.rf(gg + jj + 1, 0) / sp.gamma(gg + jj + 1) if False else sp.factorial(jj) * xi**jj * (1 / sp.gamma(gg + jj + 1))
for q in (2, 3, 4):
    for gv in range(-q - 3, 3):
        M = sp.Matrix([[sp.limit(Nv(g, jj), g, gv) for jj in range(1, q + 1)],
                       [sp.limit(Nv(g + 1, jj), g, gv) for jj in range(1, q + 1)]])
        r = M.subs(xi, sp.Rational(3, 7)).rank()
        if r < 2:
            print("(2) q = %d: N^g, N^(g+1) dependent on V_q at g = %d (rows %s)" % (q, gv, list(M.subs(xi, sp.Rational(3, 7)))))
# generic g
for q in (2, 3):
    M = sp.Matrix([[Nv(g, jj) for jj in range(1, q + 1)], [Nv(g + 1, jj) for jj in range(1, q + 1)]])
    d = sp.gammasimp(M[0, 0] * M[1, 1] - M[0, 1] * M[1, 0])
    print("(2) generic g, minor on t, t^2:", sp.factor(sp.simplify(d)))
# (3) Proposition J
a, b, a2, b2, m = sp.symbols("a b ap bp m")
for e in (0, 1, 2):
    r1 = (m + 1) * (a / (m + e + 1) + b)  # from Phi J = (aJ + bt) Phi
    r2 = a2 / (m + e + 1) + b2             # from Phi t = (a'J + b't) Phi
    num = sp.together(r1 - r2).as_numer_denom()[0]
    eqs = sp.Poly(sp.expand(num), m).all_coeffs()
    print("(3) e = %d: solutions" % e, sp.solve(eqs, [b, a2, b2], dict=True))
