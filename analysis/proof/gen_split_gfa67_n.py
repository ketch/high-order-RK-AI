"""Generic branch of F(n,7,9): G((1-t)^n (w0 - t); 6, 7) with w0 != 1, split by the (5,5) weight list for
weight (1-t)^n (proof NOTES Sec. 2b), as analysis/moments/gen_split_gfa67.py does for n = 1.
Two-kill at stages 6, 7: u = X b + Y A^T b + Z C b with u6 = u7 = 0 puts stages 1..5 in G(r;5,5),
r = X w + Y J*w + Z t w in (1-t)^n W_2, r != 0 (w, J*w, t w independent since w0 != 1). So r/(1-t)^n is one of
(ii) t^2 - 10t/(n+7) + 20/((n+6)(n+7)), (iii) t^2 - 8t/(n+6) + 12/((n+5)(n+6)), or a point-mass weight
(moments of r equal m x^(k-1), k = 1..4; unknowns q0, q1, m, x: one system for all three).
Base equations: analysis/lower_bound/genweight.py with weight w0 + w1 t + ... + w_{n+1} t^(n+1) whose
coefficients are tied to (1-t)^n (w0 - t) by linear equations; saturation by w0 - 1 for msolve -S.
Usage: python gen_split_gfa67_n.py n [prime]   -> gfa67n{n}_{ii,iii,pm}.ms"""
import os, subprocess, sys, tempfile
import sympy as sp

n = int(sys.argv[1]); prime = sys.argv[2] if len(sys.argv) > 2 else "1073741827"
t, s_ = sp.symbols("t s")
W = sp.symbols(f"w0:{n + 2}")
target = sp.Poly(sp.expand((1 - t) ** n * (W[0] - t)), t)
omega_str = ":".join([f"w{i}" for i in range(n + 1)] + [str(target.coeff_monomial(t ** (n + 1)))])
tie = [sp.expand(W[i] - target.coeff_monomial(t ** i)) for i in range(1, n + 1)]  # w_i in terms of w0
here = os.path.dirname(os.path.abspath(__file__))
with tempfile.TemporaryDirectory() as d:
    f = os.path.join(d, "base.ms")
    subprocess.run([sys.executable, os.path.join(here, "..", "lower_bound", "genweight.py"), "6", "7", f, omega_str,
                    f"char={prime}"], check=True, stdout=subprocess.DEVNULL)
    lines = open(f).read().strip().split("\n")
names, base = lines[0], [l.rstrip(",") for l in lines[2:]]
assert lines[1] == prime and len(base) == 31
w = (1 - t) ** n * (W[0] - t)
Jw = sp.integrate(w.subs(t, s_), (s_, t, 1))
X, Y, Z, q0, q1, m, x = sp.symbols("X Y Z q0 q1 m x")
r = sp.expand(X * w + Y * Jw + Z * t * w)
b6, b7, c6, c7, a76 = sp.symbols("b6 b7 c6 c7 a7_6")
kill = [X * b6 + Y * b7 * a76 + Z * c6 * b6, b7 * (X + Z * c7)]
mom = lambda f, k: sp.integrate(sp.expand(f * t ** k), (t, 0, 1))
cases = {"ii": t**2 - sp.Rational(10, n + 7) * t + sp.Rational(20, (n + 6) * (n + 7)),
         "iii": t**2 - sp.Rational(8, n + 6) * t + sp.Rational(12, (n + 5) * (n + 6)),
         "pm": t**2 + q1 * t + q0}
for name, q in cases.items():
    match = sp.Poly(sp.expand(r - (1 - t) ** n * q), t).all_coeffs()
    extra = list(match) + kill + tie
    v = names + ",X,Y,Z"
    if name == "pm":
        extra += [mom((1 - t) ** n * q, k) - m * x ** (k - 1) for k in range(1, 5)]
        v += ",q0,q1,m,x"
    extra = [sp.expand(sp.fraction(sp.together(sp.expand(e)))[0]) for e in extra]
    extra = [e for e in extra if e != 0]
    txt = v + "\n" + prime + "\n" + ",\n".join(base + [str(e).replace("**", "^") for e in extra] + [str(sp.expand(W[0] - 1))]) + "\n"
    assert "(" not in txt and ")" not in txt
    open(f"gfa67n{n}_{name}.ms", "w").write(txt)
    print(name, len(base) + len(extra) + 1, "equations,", len(v.split(",")), "unknowns")
