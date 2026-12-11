"""Ranks of the degree <= 1 part of the p = 7 equations (curve_exact.py) at a few rational th."""
import sympy as sp
import curve_exact as CE
th, z, eqs = CE.th, CE.z, CE.eqs
lin = [e for e in eqs if sp.Poly(e, *z).total_degree() <= 1]
A, b = sp.linear_eq_to_matrix(lin, z)
for tv in (sp.Rational(1, 20), sp.Rational(3, 7), sp.Rational(-2, 11)):
    At = A.subs(th, tv); bt = b.subs(th, tv)
    print("th = %s: rank A = %d, rank [A|b] = %d" % (tv, At.rank(), At.row_join(bt).rank()))
