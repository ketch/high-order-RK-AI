"""Small conversion helpers between sympy expressions and python-flint fmpz_mpoly."""
import flint
import sympy as S

_ctx = {}


def ctx(names):
    names = tuple(names)
    if names not in _ctx:
        _ctx[names] = flint.fmpz_mpoly_ctx.get(names, 'lex')
    return _ctx[names]


def to_fl(expr, names):
    """Integer primitive polynomial (denominators cleared) as fmpz_mpoly."""
    syms = [S.Symbol(n) for n in names]
    p = S.Poly(S.expand(expr), *syms, domain=S.QQ)
    _, p = p.clear_denoms(convert=True)
    C = ctx(names)
    return C.from_dict({tuple(mon): int(cf) for mon, cf in p.terms()})


def to_sym(P):
    names = P.context().names()
    syms = [S.Symbol(n) for n in names]
    e = 0
    for mon, cf in P.to_dict().items():
        term = S.Integer(int(cf))
        for s_, ex in zip(syms, mon):
            term *= s_**ex
        e += term
    return e


def factors(P):
    """Irreducible factors (primitive, positive leading) with multiplicities."""
    cst, fl = P.factor()
    return [(q, e) for q, e in fl]


def vars_of(P):
    names = P.context().names()
    degs = P.degrees()
    return {n for n, d in zip(names, degs) if d > 0}
