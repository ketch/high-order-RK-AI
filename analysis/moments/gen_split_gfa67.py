"""Split the generic (A') branch G((1-t)(alpha-t);6,7), alpha != 1 (analysis/lower_bound/ms/gfa_6_7.ms:
weight t^2 + w1 t + w0 with w0 + w1 + 1 = 0, i.e. (1-t)(w0-t), alpha = w0) by the (5,5) weight list
(FINDINGS 21). Two-kill at stages 6, 7: u = x b + y A^T b + z C b with u6 = u7 = 0, and stages 1..5 with
weights u solve G(r;5,5), r = x w + y J*w + z t w, J*w(t) = int_t^1 w. Since G(r;5,5) is solvable only for
r proportional to (1-t) q_j (five q_j), each branch adds: r/(1-t) = q_j (scale absorbed into x,y,z),
u6 = x b6 + y b7 a7_6 + z c6 b6 = 0, u7 = b7 (x + z c7) = 0. The irrational pair is one system with
q1 = -1 ± sqrt(21)/14, q0 = -1/4 - q1/2 as variables."""
import sympy as sp
t, al, x, y, z, Q0, Q1 = sp.symbols('t w0 x y z q0 q1')
w = (1 - t) * (al - t)
Jw = sp.integrate(w.subs(t, sp.Symbol('s')), (sp.Symbol('s'), t, 1))
r = sp.expand(x * w + y * Jw + z * t * w)
quo, rem = sp.div(sp.Poly(r, t), sp.Poly(1 - t, t))
assert rem.is_zero
src = open("../lower_bound/ms/gfa_6_7.ms").read().strip().split("\n")
vars0, prime, eqs0 = src[0], src[1], "\n".join(src[2:])
assert "x" not in vars0.split(",") and "y" not in vars0.split(",")
b6, b7, c6, c7, a76 = sp.symbols('b6 b7 c6 c7 a7_6')
kill = [sp.expand(x * b6 + y * b7 * a76 + z * c6 * b6), sp.expand(b7 * (x + z * c7))]
cases = {"q1": (sp.Rational(1, 7), -1), "q4": (sp.Rational(2, 7), sp.Rational(-8, 7)),
         "q5": (sp.Rational(5, 14), sp.Rational(-5, 4)), "qirr": (Q0, Q1)}
for name, (q0, q1) in cases.items():
    target = sp.Poly(t**2 + q1 * t + q0, t)
    match = [sp.expand(sp.denom(sp.together(e)) * e) if False else e for e in (sp.Poly(quo, t) - target).all_coeffs()]
    match = [sp.expand(sp.fraction(sp.together(e))[0]) for e in match]
    extra = match + kill
    v = vars0 + ",x,y,z"
    if name == "qirr":
        extra += [sp.expand(196 * (Q1 + 1)**2 - 21), sp.expand(4 * Q0 + 2 * Q1 + 1)]
        v += ",q0,q1"
    txt = v + "\n" + prime + "\n" + eqs0.rstrip().rstrip(",") + ",\n" + ",\n".join(str(e).replace("**", "^") for e in extra) + "\n"
    assert "(" not in txt and ")" not in txt
    open(f"gfa67_{name}.ms", "w").write(txt)
    print(name, "extra equations:", [str(e)[:60] for e in extra])
