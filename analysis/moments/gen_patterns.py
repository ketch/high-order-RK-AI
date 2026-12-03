"""Moment-pattern systems for the weighted spine system G(omega;p,s), p = s (words of length <= p-2):
omega-free word constraints sum_{i>=2} b_i (w c / lambda_w - C^k c)_i = 0, moment variables
M_k = sum b_i c_i^k (k = 1..p-1), and for each zero pattern Z (a proper subset of {1..p-1}) the equations
M_k = 0 (k in Z) and z * prod_{k not in Z} M_k = 1. Usage: python gen_patterns.py s [prime]
Writes pat{s}{s}_Z.ms with variables z, a_ij, b_i, M_k (msolve -e 1+#a+#b gives the M-ideal)."""
import itertools, sympy as sp, sys
s = int(sys.argv[1]); p = s; L = p - 2
prime = int(sys.argv[2]) if len(sys.argv) > 2 else 1073741827
a = {(i, j): sp.Symbol(f"a{i}{j}") for i in range(2, s + 1) for j in range(1, i)}
A = sp.zeros(s, s)
for (i, j), v in a.items(): A[i - 1, j - 1] = v
c = A * sp.ones(s, 1); C = sp.diag(*c)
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
        e = sp.expand(sum(b[i - 2] * d[i - 1] for i in range(2, s + 1)))
        if e != 0: cons.append(sp.expand(e * sp.denom(sp.together(e))) if False else e)
cons = [sp.expand(sp.fraction(sp.together(e))[0]) for e in cons]
M = sp.symbols(f"M1:{p}"); z = sp.Symbol('z')
mom = [sp.expand(M[k - 1] - sum(b[i - 2] * c[i - 1] ** k for i in range(2, s + 1))) for k in range(1, p)]
vars_ = [z] + list(a.values()) + b + list(M)
print("constraints", len(cons), "variables", len(vars_), "eliminate", 1 + len(a) + len(b), file=sys.stderr)
for r in range(0, p - 1):
    for Z in itertools.combinations(range(1, p), r):
        eqs = cons + mom + [M[k - 1] for k in Z]
        eqs.append(sp.expand(z * sp.Mul(*[M[k - 1] for k in range(1, p) if k not in Z]) - 1))
        txt = ",".join(map(str, vars_)) + "\n" + str(prime) + "\n" + ",\n".join(str(e).replace("**", "^") for e in eqs) + "\n"
        assert "(" not in txt and ")" not in txt
        open(f"pat{s}{s}_" + ("".join(map(str, Z)) or "none") + ".ms", "w").write(txt)
