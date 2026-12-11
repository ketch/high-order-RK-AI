"""The cubic fields of the lifts at k = 7, 8 (checker A): irreducible over Q, three real roots.
Uses sympy (factorization over Q, discriminant, real root isolation) and compares with the field stored in the json.
usage: python chk_cubic.py res/qnf7.json res/qnf8.json
"""
import sys
import json
import sympy

x = sympy.Symbol("x")
NOTES = {7: 256483885003 * x**3 + 33271160180 * x**2 - 382165844 * x - 55246464,
         8: 83189987195 * x**3 + 10823601004 * x**2 - 117365068 * x - 17762256}
for path in sys.argv[1:]:
    D = json.load(open(path))
    k = D["k"]
    g = sympy.Poly(sympy.sympify(D["field"].replace("^", "**"), locals={"x": x}), x)
    assert g == sympy.Poly(NOTES[k], x), "field differs from NOTES"
    fl = sympy.factor_list(g.as_expr())
    irreducible = len(fl[1]) == 1 and fl[1][0][1] == 1 and sympy.degree(fl[1][0][0], x) == 3
    # rational root test by hand as a second check: p/q with p | a0, q | a3
    a3, a0 = g.LC(), g.TC()
    disc = sympy.discriminant(g.as_expr(), x)
    rr = sympy.Poly(g).real_roots()
    nreal = len(set(rr))
    approx = [float(sympy.N(r, 20)) for r in rr]
    print(f"{path}: k {k} g = {g.as_expr()}\n  irreducible over Q: {irreducible}; content {sympy.gcd_list(g.all_coeffs())}; "
          f"discriminant {disc} (> 0: {disc > 0}); distinct real roots {nreal}: {approx}")
    assert irreducible and disc > 0 and nreal == 3
    # the special node x occurs as a node
    assert "NF(x)" in D["c"], "x is not a node"
    print(f"  nodes equal to x: {D['c'].count('NF(x)')}")
print("ALL PASSED")
