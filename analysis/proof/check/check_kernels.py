"""Check that the zero-weight combinations quoted in proof NOTES Secs. 3-4 lie in ker rho (proof checker).
u_w = (b^T Z_1..Z_l)^T has weight w*(om) = Z_l*..Z_1* om (Z_1* first), A* = J* (int_t^1), C* = times t."""
import sympy as sp
t, al = sp.symbols("t alpha")
Js = lambda f: sp.integrate(f, (t, t, 1))
def ws(w, om):
    for z in w:
        om = Js(om) if z == "A" else t * om
    return sp.expand(om)
# Sec. 4: omega = alpha - t. (A^T)^2 b <-> "AA", A^T C b <-> "CA", C A^T b <-> "AC", C^2 b <-> "CC"
om = al - t
d1 = (1 - al) * ws("", om) + (al - 2) * ws("A", om) + (al - 1) * ws("C", om) + 2 * ws("AA", om) + ws("CA", om)
d2 = (1 - al) * ws("", om) + (al - 2) * ws("A", om) + (al - 1) * ws("C", om) + 3 * ws("AA", om) + ws("AC", om)
d3 = (4*al - 3) * ws("", om) - 4*(al - 1) * ws("A", om) - 2*(2*al - 1) * ws("C", om) - 6 * ws("AA", om) + ws("CC", om)
print("Sec 4 d1, d2, d3 weights:", [sp.simplify(d) for d in (d1, d2, d3)])
R = sp.Matrix([[sp.Poly(ws(w, om), t).coeff_monomial(t**k) for w in ["", "A", "C", "AA", "AC", "CA", "CC"]] for k in range(4)])
print("Sec 4: dim R (alpha generic) =", R.rank(), "; at alpha = 1:", R.subs(al, 1).rank())
# Sec. 3: omega = 1 - t (n = 1): delta = A^T b - (1-C) b / 2, eps = A^T C b - (1-C)(1+2C) b / 6
om = 1 - t
delta = ws("A", om) - (ws("", om) - ws("C", om)) / 2
eps = ws("CA", om) - (ws("", om) + ws("C", om) - 2 * ws("CC", om)) / 6
print("Sec 3 delta, eps weights:", sp.simplify(delta), sp.simplify(eps))
