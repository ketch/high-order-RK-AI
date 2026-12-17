"""Is y = g0(t) + g1(t) w a square in K24 = Q(t, w), h12(t) = 0, w^2 = delta(t)?  Factor
Res_t(h12(t), (x^2 - g0(t))^2 - g1(t)^2 delta(t)) over Q (degree 48 in x): a square gives two factors of degree 24
(norms of x - gamma and x + gamma) or a finer splitting; an irreducible resultant means not a square [X]."""
import flint
def mp_from_coeffs(c2, coeffs, var_index, nvars=2):
    terms = {}
    for i, c in enumerate(coeffs):
        mon = [0]*nvars; mon[var_index] = i
        terms[tuple(mon)] = c
    return c2.from_dict(terms)
def square_test(h12, delta, g0, g1):
    c2 = flint.fmpq_mpoly_ctx.get(('t', 'x'), 'lex'); t, x = c2.gens()
    H = mp_from_coeffs(c2, h12.coeffs(), 0); Dl = mp_from_coeffs(c2, delta.coeffs(), 0)
    G0 = mp_from_coeffs(c2, g0.coeffs(), 0); G1 = mp_from_coeffs(c2, g1.coeffs(), 0)
    Q4 = (x**2-G0)**2-G1**2*Dl
    R = H.resultant(Q4, 't')
    c, fl = R.factor()
    return sorted((int(f.degrees()[1]), m) for f, m in fl)
def square_test_K12(h12, z):
    """z in K12: factor degrees of Res_t(h12(t), x^2 - z(t)); two distinct factors of degree 12 = square"""
    c2 = flint.fmpq_mpoly_ctx.get(('t', 'x'), 'lex'); t, x = c2.gens()
    H = mp_from_coeffs(c2, h12.coeffs(), 0); Z = mp_from_coeffs(c2, z.coeffs(), 0)
    R = H.resultant(x**2-Z, 't'); c, fl = R.factor()
    return sorted((int(f.degrees()[1]), m) for f, m in fl), fl
