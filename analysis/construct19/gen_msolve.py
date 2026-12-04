"""Constructor: write msolve input for the polynomial construction system with rational parameters.
Usage: python gen_msolve.py OUT PRIME"""
import sys
import sympy as sp
from polysys import Poly
R = sp.Rational
fixed = {"c2": R(3, 20), "c3": R(26, 75), "c5": R(5, 23), "c7": R(5, 16), "b12": R(2, 45), "b14": R(6, 41)}
sat = tuple(sys.argv[3].split(",")) if len(sys.argv) > 3 else ()
P = Poly(fixed, ("z1", R(-14, 25)), sat)
nv, ne = P.msolve_input(int(sys.argv[2]), sys.argv[1])
print("vars", nv, "polys", ne)
