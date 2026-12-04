"""Constructor: msolve input with the opening fixed exactly (c3, c5, c7, c8 rational; c6, a65, a87 from opening_exact)
and the equation d4.u dropped (it carries the 4th opening relation R4). Usage: python gen_msolve2.py OUT PRIME [sat vars]"""
import sys
import sympy as sp
from polysys import Poly
from opening_exact import exact_opening
R = sp.Rational
fixed = {"c2": R(3, 20), "c3": R(26, 75), "c5": R(5, 23), "c7": R(5, 16), "b12": R(2, 45), "b14": R(6, 41)}
c8 = R(61, 100)
c6, a65, a87 = exact_opening(fixed["c2"], fixed["c3"], fixed["c5"], fixed["c7"], c8, c6_ref=0.215)[1]
print("opening:", float(c6), float(a65), float(a87))
sat = tuple(sys.argv[3].split(",")) if len(sys.argv) > 3 else ()
P = Poly(fixed, ("z1", R(-14, 25)), sat, subs={"c6": c6, "c8": c8, "a65": a65, "a87": a87}, drop=("d4.u",))
nv, ne = P.msolve_input(int(sys.argv[2]), sys.argv[1])
print("vars", nv, "polys", ne)
