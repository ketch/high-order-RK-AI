# Checker B, round 7: case A of the scale-zero system on the slice k = k0 (to identify a positive-dimensional
# component); same equations and saturation as gen_msolve.py variant "p".
import sys
import sympy as sp
exec(open(__file__.replace("gen_msolve_slice.py", "gen_msolve.py")).read().split("variant = sys.argv")[0].replace("sys.argv[1]", "None"))
k0 = int(sys.argv[2]); var = sys.argv[3] if len(sys.argv) > 3 else "k"
eqs, lead = cases["A"]
sat = sp.expand(z * k * (k - 1) * X * D * T * lead * nn[6] * piv * delta - 1)
gens2 = (z, T, s, D, X) if var == "k" else ((z, T, s, D, k) if var == "X" else (z, T, s, X, k))
def fmt2(e):
    P = sp.Poly(sp.expand(e.subs({"k": k, "X": X, "D": D}[var], k0)), *gens2)
    terms = []
    for mon, cf in P.terms():
        cf = int(cf) % p
        if cf == 0:
            continue
        m = "*".join(f"{v}^{e}" if e > 1 else str(v) for v, e in zip(gens2, mon) if e > 0)
        terms.append(str(cf) + ("*" + m if m else ""))
    out = "+".join(terms) if terms else "0"
    assert "(" not in out
    return out
with open(sys.argv[1], "x") as f:
    f.write(",".join(str(v) for v in gens2) + "\n" + str(p) + "\n")
    f.write(",\n".join(fmt2(e) for e in eqs + [sat]) + "\n")
