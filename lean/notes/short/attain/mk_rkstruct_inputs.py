# Write spancheck inputs for erk5, erk6 (rational) and erk8 (Cooper-Verner, tower w^2=21)
# by evaluating the source text of figures/structure/rkstruct.py::_classical with a symbolic w.
import ast, sys, sympy as sp
from fractions import Fraction
ROOT = sys.argv[1]
src = open(ROOT + "/figures/structure/rkstruct.py").read()
mod = ast.parse(src)
fn = [n for n in mod.body if isinstance(n, ast.FunctionDef) and n.name == "_classical"][0]
code = ast.get_source_segment(src, fn)
# replace the numeric approximation of sqrt(21) by a symbol
assert code.count("w = Fraction(isqrt(21 << 2000), 1 << 1000)") == 1
code = code.replace("w = Fraction(isqrt(21 << 2000), 1 << 1000)", "w = sp.Symbol('w')")
ns = {"Fraction": sp.Rational, "sp": sp}
exec(code, ns)
def F(a, b=None): return sp.Rational(a) if b is None else sp.Rational(a, b)
ns["Fraction"] = F
exec(code, ns)
for name in ["erk5", "erk6", "erk8"]:
    A, b = ns["_classical"](name)
    out = []
    if name == "erk8":
        out.append("var w w^2 - 21")
    for i, row in enumerate(A):
        for j, x in enumerate(row):
            x = sp.expand(sp.sympify(x))
            if x != 0:
                out.append(f"a {i+1} {j+1} {str(x).replace('**','^')}")
    for i, x in enumerate(b):
        x = sp.expand(sp.sympify(x))
        if x != 0:
            out.append(f"b {i+1} {x}")
    open(f"{name}.txt", "w").write("\n".join(out) + "\n")
    print(name, len(A), "stages")
