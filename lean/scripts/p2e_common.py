"""Shared helpers for the Phase II part (e) blueprint scripts (thm:A Steps 4-5, app:computer).

Exact arithmetic only (sympy over ZZ/QQ). The parameter of proof.tex (n) is `nu` here, as in the
appendix of proof.tex. Written independently of writeup/proof/check_proof.py (same definitions).

<F> := int_0^1 (1-t)^nu F(t) dt, computed on monomials by M_i = i!/((nu+1)...(nu+i+1)).
"""
import sympy as sp

t, x, y, nu, c8 = sp.symbols("t x y nu c8")
m_ = sp.Symbol("m")  # shift variable for nonvanishing checks

f_pol = 17*nu**3 - 56*nu**2 - 619*nu - 942
g_pol = 17*nu**3 - 5*nu**2 - 680*nu - 1600
e_pol = 1019*nu**3 + 1387*nu**2 - 13031*nu - 25663
P10_pol = (181897*nu**10 + 3754408*nu**9 + 89596044*nu**8 + 1275659528*nu**7 + 13565439206*nu**6
           + 110529346632*nu**5 + 610179068588*nu**4 + 2120860570232*nu**3 + 4421968363929*nu**2
           + 5053769416720*nu + 2436961000000)


def M(i, a=nu):
    """int_0^1 t^i (1-t)^a dt = i!/((a+1)...(a+i+1))."""
    return sp.factorial(i) / sp.prod([a + l for l in range(1, i + 2)])


def bracket(F, a=nu):
    """int_0^1 (1-t)^a F(t) dt for F polynomial in t (coefficients in x, y, nu, ...)."""
    P = sp.Poly(sp.expand(F), t)
    return sp.together(sum(coef * M(k[0], a) for k, coef in P.terms()))


def J(F):
    """(JF)(t) = int_0^t F."""
    return sp.integrate(sp.expand(F), (t, 0, t))


def harmless_factor(fac):
    """True if fac (irreducible, in nu only) is nu + l with l a positive integer, or a constant."""
    fac = sp.expand(fac)
    if fac.is_number:
        return fac != 0
    if fac.free_symbols != {nu}:
        return False
    P = sp.Poly(fac, nu)
    if P.degree() != 1:
        return False
    a, b = P.all_coeffs()
    l = sp.Rational(b, a)
    return l.is_integer and l >= 1


def harmless(expr):
    """Nonzero constant times a product of powers of (nu+l), l >= 1 integer."""
    expr = sp.factor(expr)
    if expr.is_number:
        return expr != 0
    return all(harmless_factor(fc) for fc, _ in sp.factor_list(expr)[1])


def split_harmless(expr):
    """Return (constant, {l: mult}, rest) with expr = constant * prod (nu+l)^mult * rest."""
    c, facs = sp.factor_list(sp.expand(expr))
    lmap, rest = {}, []
    for fc, mlt in facs:
        if harmless_factor(fc):
            P = sp.Poly(fc, nu)
            a, b = P.all_coeffs()
            c *= a**mlt
            lmap[int(sp.Rational(b, a))] = lmap.get(int(sp.Rational(b, a)), 0) + mlt
        else:
            rest.append((fc, mlt))
    return c, dict(sorted(lmap.items())), rest


def numer_int(expr, gens):
    """Write expr = num/den with num in ZZ[gens] primitive-ish; returns (num, den) as expressions,
    den free of the polynomial variables listed in gens except nu. No content removal."""
    num, den = sp.fraction(sp.together(sp.expand(expr) if not isinstance(expr, sp.Expr) else expr))
    return sp.expand(num), sp.expand(den)


def N_content(expr, var):
    """N_var(expr) of proof.tex: reduced numerator with its content in `var` removed.
    Returns (prim, content, den) with expr = content * prim / den, prim in ZZ[...] primitive as a
    polynomial in var over ZZ[other vars]."""
    num, den = sp.fraction(sp.factor(sp.together(expr)))
    P = sp.Poly(sp.expand(num), var)
    cont, prim = P.primitive()  # content over the coefficient ring (gcd of coefficients)
    return prim.as_expr(), sp.factor(cont), sp.factor(den)


def lean_poly(e, gens, names=None):
    """Integer polynomial -> Lean expression string (Horner-free sum of monomials)."""
    names = names or [str(g) for g in gens]
    P = sp.Poly(sp.expand(e), *gens)
    terms = []
    for mon, c in sorted(P.terms(), reverse=True):
        assert c == int(c), c
        c = int(c)
        parts = [] if (abs(c) == 1 and any(mon)) else [str(abs(c))]
        for g, k in zip(names, mon):
            if k == 1:
                parts.append(g)
            elif k > 1:
                parts.append(f"{g} ^ {k}")
        terms.append(("- " if c < 0 else "+ ") + " * ".join(parts))
    if not terms:
        return "0"
    s = " ".join(terms)
    return s[2:] if s.startswith("+ ") else "-" + s[1:]


def size_stats(e, gens):
    """(number of terms, max bit length of a coefficient, degrees)."""
    P = sp.Poly(sp.expand(e), *gens)
    coeffs = [int(c) for c in P.coeffs()]
    return dict(terms=len(coeffs), maxbits=max(abs(c).bit_length() for c in coeffs) if coeffs else 0,
                degs=P.degree_list())


def nonvanishing_natural(poly, var=nu, verbose=True):
    """poly in ZZ[var]: smallest N0 such that poly(m+N0) has all coefficients of one strict sign,
    and the values at 0..N0-1 (all must be nonzero). Returns (N0, values, shifted coefficients)."""
    P = sp.Poly(sp.expand(poly), var)
    N0 = 0
    while True:
        S = sp.Poly(sp.expand(P.as_expr().subs(var, m_ + N0)), m_)
        cf = S.all_coeffs()
        if all(c > 0 for c in cf) or all(c < 0 for c in cf):
            break
        N0 += 1
        assert N0 < 1000
    vals = [P.eval(k) for k in range(N0)]
    assert all(v != 0 for v in vals), (poly, vals)
    return N0, vals, cf
