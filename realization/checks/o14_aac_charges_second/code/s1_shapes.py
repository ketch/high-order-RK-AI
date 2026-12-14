"""Step 1. Where Z has points whose left quintic has f_5 = 0 of the dependent kind, exactly over Q.

(a) Positive control of the equation builder: the ten constant sections (f_d, t^(d-6)) and (t^(d-6), f_d) of
    prop:rank6 satisfy the eight equations identically in lambda_0 (the reflected ones for lambda_0 != 0).
(b) Positive control of the shape/minor code: for the degree-five dependent shapes of lem:depshapes (valuation
    m = 1..4, recurrence quoted from the note), the gcd of the 5x5 minors of the 8x5 system in g must be
    (lambda-1)^3 Phi_12, Phi_10, Phi_5, 1 (note, after lem:depshapes).
(c) Own derivation: all cubics f = t + a t^2 + b t^3 (valuation one, degree <= 3) for which the four central
    columns (t-l)f, t(t-l)f, (t-l)Jf, J^2 f are dependent.
(d) For that cubic shape: gcd of the 5x5 minors of the eight equations in g, factored over Q.
Exact sympy arithmetic throughout.
"""
import sys
import itertools
import sympy as sp
from fractions import Fraction as Fr
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import core

l = sp.Symbol("l")       # lambda_0
gs = sp.symbols("g1:6")
zero = sp.Integer(0)


def eq_matrix_in_g(fvec):
    """8x5 matrix M with M[k][j] = coefficient of g_{j+1} in the k-th central form."""
    E = core.eight_forms(l, fvec, list(gs), zero)
    return sp.Matrix([[sp.expand(sp.diff(e, gj)) for gj in gs] for e in E])


def minors_gcd(M, r):
    rows = range(M.rows)
    cols = range(M.cols)
    g = sp.Integer(0)
    for R in itertools.combinations(rows, r):
        for C in itertools.combinations(cols, r):
            d = sp.factor_terms(sp.expand(M.extract(list(R), list(C)).det(method="berkowitz")))
            d = sp.numer(sp.together(d))
            g = sp.gcd(g, d)
            if g == 1:
                return sp.Integer(1)
    return g


def main():
    out = []
    # ---------------------------------------------------------------- (a)
    fds = {7: [1, -14, 56, -84, 42], 8: [1, -16, 72, -120, 66], 9: [1, -18, 90, -165, 99],
           10: [1, -20, 110, -220, 143], 11: [1, -22, 132, -286, Fr(1001, 5)]}
    ok = True
    for d, fd in fds.items():
        mono = [0] * 5
        mono[d - 7] = 1
        fdS = [sp.Rational(c) for c in fd]
        E1 = [sp.expand(e) for e in core.eight_forms(l, fdS, mono, zero)]
        E2 = [sp.expand(e) for e in core.eight_forms(l, mono, fdS, zero)]
        z1 = all(e == 0 for e in E1)
        # reflected section: (t^(d-6), f_d) in Z for lambda != 0; expect each form to be a multiple of l
        z2 = all(sp.rem(sp.Poly(e, l), sp.Poly(l, l)).is_zero for e in E2) if True else None
        c1 = sp.expand(core.coupling(fdS, mono, zero))
        out.append(f"(a) d={d}: (f_d, t^{d-6}) satisfies all eight identically: {z1};"
                   f" (t^{d-6}, f_d): forms = {[sp.factor(e) for e in E2]}; coupling(f_d,t^{d-6}) = {c1}")
        ok &= z1
    out.append(f"(a) PASS: {ok}")

    # ---------------------------------------------------------------- (b) positive control, degree-5 dependent shapes
    expected_deg = {1: 3 + 12, 2: 10, 3: 5, 4: 0}
    for m in range(1, 5):
        pi = {m: sp.Integer(1)}
        for i in range(m, 5):
            pi[i + 1] = sp.Rational((i - m) * (i + 2) - 7 * (5 - m), (i + 1) * (i + 1 - m)) * pi[i]
        fvec = [pi.get(i, 0) * (1 / l) ** i for i in range(1, 6)]
        fvec = [sp.expand(c * l ** 5) for c in fvec]
        # check the four central columns are dependent
        M = eq_matrix_in_g(fvec)
        G = sp.factor(minors_gcd(M, 5))
        Gp = sp.Poly(G, l)
        # strip powers of l (the nonzero parameter)
        while Gp.degree() > 0 and Gp.eval(0) == 0:
            Gp = sp.Poly(sp.cancel(Gp.as_expr() / l), l)
        out.append(f"(b) m={m}: pi = {[pi.get(i, 0) for i in range(1, 6)]}; gcd of 5x5 minors (l-powers removed) "
                   f"= {sp.factor(Gp.as_expr())}  [degree {Gp.degree()}, expected {expected_deg[m]}]")

    # ---------------------------------------------------------------- (c) cubic dependent shapes
    a, b = sp.symbols("a b")
    F = {1: sp.Integer(1), 2: a, 3: b}
    Jf = core.Jint(F)
    cols = [core.lin_shift(F, l), core.lin_shift(core.tmul(F), l), core.lin_shift(Jf, l), core.Jint(Jf)]
    C = sp.Matrix([[sp.expand(c.get(e, 0)) for c in cols] for e in range(1, 6)])   # 5 x 4
    mins = [sp.factor(C.extract(list(R), [0, 1, 2, 3]).det()) for R in itertools.combinations(range(5), 4)]
    out.append(f"(c) 4x4 minors of the 5x4 coefficient matrix of the central columns for f = t + a t^2 + b t^3:")
    for mm in mins:
        out.append(f"      {mm}")
    sol = sp.solve([sp.numer(sp.together(mm)) for mm in mins], [a, b], dict=True)
    out.append(f"(c) solutions (a, b): {sol}")
    # The shape of the note's recurrence for valuation m=1, degree n=3: c = (n-m)(n+2) = 10
    pi = {1: sp.Integer(1)}
    for i in range(1, 3):
        pi[i + 1] = sp.Rational((i - 1) * (i + 2) - 10, (i + 1) * i) * pi[i]
    out.append(f"(c) degree-3 analogue of the lem:depshapes recurrence (c = (3-1)(3+2) = 10): pi = {pi}, "
               f"next factor at i=3: {(3 - 1) * (3 + 2) - 10}")
    cubic = [sp.Integer(1), -5 / l, 5 / l ** 2, sp.Integer(0), sp.Integer(0)]
    rel = core.padd(core.lin_shift(core.padd(core.tmul({i + 1: c for i, c in enumerate(cubic)}),
                                             core.pscale(core.Jint({i + 1: c for i, c in enumerate(cubic)}), -2)), l),
                    core.pscale(core.Jint(core.Jint({i + 1: c for i, c in enumerate(cubic)})), -10))
    out.append(f"(c) check (t-l)(tf - 2Jf) - 10 J^2 f = 0 for f = t - 5t^2/l + 5t^3/l^2: "
               f"{all(sp.simplify(v) == 0 for v in rel.values())}")

    # ---------------------------------------------------------------- (d) gcd of minors for the cubic shape
    fvec = [l ** 2, -5 * l, sp.Integer(5), sp.Integer(0), sp.Integer(0)]     # l^2 * (t - 5t^2/l + 5t^3/l^2)
    M = eq_matrix_in_g(fvec)
    G = minors_gcd(M, 5)
    out.append(f"(d) cubic shape f = l^2 t - 5 l t^2 + 5 t^3: gcd of the 5x5 minors of the eight equations in g = "
               f"{sp.factor(G)}")
    r4 = minors_gcd(M, 4)
    out.append(f"(d) gcd of the 4x4 minors = {sp.factor(r4)}")
    theta4 = 66 * l ** 4 - 132 * l ** 3 + 84 * l ** 2 - 18 * l + 1
    out.append(f"(d) theta_4 factorization over Q: {sp.factor_list(theta4)}; theta_4(1-l) - theta_4(l) = "
               f"{sp.expand(theta4.subs(l, 1 - l) - theta4)}")
    print("\n".join(out))


if __name__ == "__main__":
    main()
