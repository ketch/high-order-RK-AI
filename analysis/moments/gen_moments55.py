"""Moment-coordinate test at (p,s) = (5,5) (FUTURE_TASKS, admissible-weight table, first step).
Weighted spine system G(omega;5,5): b^T w c = int omega (w.t) for spine words w of length <= 3.
Word w of length k maps t to lambda_w t^(k+1), so the system is equivalent to
  (i)  sum_{i>=2} b_i d_w,i = 0 with d_w = w c / lambda_w - C^k c   (omega-free word constraints)
  (ii) m_{k+1} = sum_i b_i c_i^(k+1), k = 0..3                       (moments of omega).
Test (suggested by a ChatGPT review): do all solutions with m1 m2 m3 m4 != 0 have point-mass moments
(m1 m3 = m2^2 and m2 m4 = m3^2)? Writes msolve inputs with moment variables M1..M4 (M_k - sum b_i c_i^k = 0) and a saturation
variable z:
  geo1.ms: (i) and z * M1 M2 M3 M4 (M1 M3 - M2^2) - 1 = 0
  geo2.ms: (i) and z * M1 M2 M3 M4 (M2 M4 - M3^2) - 1 = 0
  ctrl.ms: (i) and z * M1 M2 M3 M4 - 1 = 0 (positive control: point-mass witnesses exist, so not empty)
An empty system ([1]) means the relation holds on every solution with all moments nonzero (mod p).
Polynomials are fully expanded (msolve parenthesis bug); the script asserts no '(' is written."""
import itertools, sympy as sp, sys
s, L = 5, 3
a = {(i, j): sp.Symbol(f"a{i}{j}") for i in range(2, s + 1) for j in range(1, i)}
A = sp.zeros(s, s)
for (i, j), v in a.items(): A[i - 1, j - 1] = v
c = A * sp.ones(s, 1)
C = sp.diag(*c)
b = [sp.Symbol(f"b{i}") for i in range(2, s + 1)]
t = sp.Symbol('t')
cons = []
for k in range(1, L + 1):
    for w in itertools.product("AC", repeat=k):
        if all(x == "C" for x in w): continue
        v, poly = c, t
        for op in reversed(w):
            v = (A if op == "A" else C) * v
            poly = sp.integrate(poly, (t, 0, t)) if op == "A" else t * poly
        lam = sp.Poly(poly, t).LC()
        d = v / lam - (C ** k) * c
        cons.append(sp.expand(sum(b[i - 2] * d[i - 1] for i in range(2, s + 1))))
m = [sp.expand(sum(b[i - 2] * c[i - 1] ** (k + 1) for i in range(2, s + 1))) for k in range(4)]
z = sp.Symbol('z'); M = sp.symbols('M1:5')
vars_ = list(a.values()) + b + list(M) + [z]
momeq = [sp.expand(M[k] - m[k]) for k in range(4)]
print("constraints", len(cons), "unknowns", len(vars_), file=sys.stderr)
prime = int(sys.argv[1]) if len(sys.argv) > 1 else 1073741827
for name, rel in (("ctrl", sp.Integer(1)), ("geo1", M[0] * M[2] - M[1] ** 2), ("geo2", M[1] * M[3] - M[2] ** 2)):
    sat = sp.expand(z * M[0] * M[1] * M[2] * M[3] * rel - 1)
    eqs = [e for e in cons if e != 0] + momeq + [sat]
    txt = ",".join(map(str, vars_)) + "\n" + str(prime) + "\n" + ",\n".join(str(e).replace("**", "^") for e in eqs) + "\n"
    assert "(" not in txt and ")" not in txt
    open(f"{name}.ms", "w").write(txt)
    print(name, "equations", len(eqs), "max degree", max(sp.Poly(e, *vars_).total_degree() for e in eqs), file=sys.stderr)
