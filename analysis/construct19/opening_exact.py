"""Constructor: exact opening from rational (c2, c3, c5, c7, c8): a65 from row 9 (P(1/2)=0, linear), a87 from COL1
(linear), c6 from the essential factor of COL2 (linear in c6). Returns rationals (c6, a65, a87).
The essential factor is the one of degree 1 in c6 that vanishes at the reference point (checked by the caller)."""
import sympy as sp
from open_sym import rels, c6 as C6, a65 as A65, a87 as A87


def exact_opening(c2, c3, c5, c7, c8, c6_ref=None):
    r9, col1, col2, v, u = rels([c2, c3, c5, C6, c7, c8, A65, A87])
    a65s = sp.solve(sp.numer(sp.together(r9)), A65)[0]
    a87s = sp.solve(sp.numer(sp.together(col1)), A87)[0]
    e = sp.numer(sp.together(col2.subs(A87, a87s).subs(A65, a65s)))
    cands = []
    for f, m in sp.factor_list(sp.Poly(e, C6))[1]:
        if f.degree() == 1:
            root = sp.solve(f.as_expr(), C6)[0]
            # discard spurious roots that make denominators vanish
            try:
                a65v = sp.nsimplify(a65s.subs(C6, root)); a87v = sp.nsimplify(a87s.subs(C6, root).subs(A65, a65v))
            except Exception:
                continue
            if a65v.is_finite and a87v.is_finite:
                cands.append((root, a65v, a87v))
    if c6_ref is not None:
        cands.sort(key=lambda r: abs(float(r[0]) - c6_ref))
    return cands


if __name__ == "__main__":
    R = sp.Rational
    cs = exact_opening(R(3, 20), R(26, 75), R(5, 23), R(5, 16), R(61, 100), c6_ref=0.206)
    for c in cs[:3]:
        print([float(x) for x in c], [len(str(x)) for x in c])
