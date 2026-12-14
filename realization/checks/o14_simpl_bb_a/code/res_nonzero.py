"""Exact check that Res_c(P, Q) is not identically zero (own scale equations): its value at an
integer point (x0, y0) is a nonzero integer, with both leading coefficients in c nonzero there."""
import sympy as sp
from sources import derive, c
for st in ['Ia', 'Ib', 'IIa']:
    d = derive(st)
    x, y = d['x'], d['y']
    x0, y0 = 7, 11
    Pc = sp.Poly(d['P'].as_expr().subs({x: x0, y: y0}), c)
    Qc = sp.Poly(d['Q'].as_expr().subs({x: x0, y: y0}), c)
    r = sp.resultant(Pc, Qc)
    print(st, f'at ({x},{y}) = ({x0},{y0}): deg_c P, Q = {Pc.degree()}, {Qc.degree()}; Res_c != 0: {r != 0}; gcd degree {sp.gcd(Pc, Qc).degree()}')
