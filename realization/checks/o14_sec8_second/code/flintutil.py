"""Small helpers: sympy -> python-flint conversion, factor stripping, logging."""
import sympy as sp
import flint

NAMES = ('b', 'x', 'z', 'X', 'r')   # beta, xi, zeta, X, auxiliary
b, x, z, X, r = sp.symbols(NAMES)
CTX = flint.fmpz_mpoly_ctx.get(NAMES, 'lex')
GENS = dict(zip(NAMES, CTX.gens()))


def to_fl(e):
    """Numerator of a rational sympy expression as fmpz_mpoly (denominator discarded: nonzero constant
    or monomial in the variables is NOT allowed -> asserted)."""
    e = sp.together(sp.expand(e))
    num, den = sp.fraction(e)
    assert den.free_symbols == set(), 'denominator with variables: %s' % den
    P = sp.Poly(sp.expand(num), *[sp.Symbol(n) for n in NAMES])
    return CTX.from_dict({tuple(m): int(c) for m, c in P.terms()})


def fl_to_sp(P):
    syms = [sp.Symbol(n) for n in NAMES]
    return sum(int(c) * sp.prod([s ** e for s, e in zip(syms, m)]) for m, c in zip(P.monoms(), P.coeffs()))


def strip(P, nonzero, log=None, label=''):
    """Factor P and drop irreducible factors that are (up to sign) in the list `nonzero`
    (polynomials known to be nonzero at every admissible point).  Returns the product of the rest,
    primitive.  Logs what was removed."""
    if P.is_zero():
        raise ValueError('zero polynomial in strip(%s)' % label)
    c, fac = P.factor()
    keep = CTX.from_dict({(0,) * len(NAMES): 1})
    removed = []
    for g, e in fac:
        if any(g == n or g == -n for n in nonzero):
            removed.append((str(g), e))
            continue
        keep = keep * g ** e
    if log is not None:
        log('  strip %s: removed %s; kept total degree %d' % (label, removed, keep.total_degree()))
    return keep


def beta_factors(P):
    """Factor a polynomial in b only; return list of (factor, exponent) with factors as fmpz_mpoly."""
    c, fac = P.factor()
    return [(g, e) for g, e in fac]
