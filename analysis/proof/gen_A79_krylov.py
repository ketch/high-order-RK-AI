"""Branch beta1 of F(n,7,9) with a_98 != 0, in Krylov coordinates (proof NOTES Sec. 3b, 7), restricted to
Omega_K = {c_2 a_32 ... a_98 != 0}. With hats meaning x^T K (row vectors, K = [c, Ac, ..., A^7 c] on stages 2..9):
  delta^ = l N - l (I - T)/(n+1),  eps^ = l T N - l (I - T)(I + (n+1) T)/((n+1)(n+2)),  u^ = (n+1) delta^ + (1 - c9) l.
beta relation: delta^ ((n+1) N + T - c9 I) = 0; E_beta: u^_7 = 0 (u^_8 = 0 holds identically); c7 = T[6,6] = 1;
beta1: eps^ = lam delta^ + mu delta^ T. Saturation by (c9 - 1) l8 (b9 != 0 iff l8 != 0 on Omega_K), written last.
Usage: python gen_A79_krylov.py [n=1] [prime]  -> A79k{n}_beta1.ms"""
import sys
import sympy as sp
from krylov import system, t

n = int(sys.argv[1]) if len(sys.argv) > 1 else 1
prime = sys.argv[2] if len(sys.argv) > 2 else "1073741827"
omega = (1 - t) ** n / sp.factorial(n)
T, N, L, eqs = system(7, 9, omega)
m = 8; I = sp.eye(m); c9 = T[7, 7]
lam, mu = sp.symbols("lam mu")
dh = L * N - L * (I - T) / (n + 1)
eh = L * T * N - L * (I - T) * (I + (n + 1) * T) / ((n + 1) * (n + 2))
uh = (n + 1) * dh + (1 - c9) * L
assert sp.expand(uh[7]) == 0
extra = [T[5, 5] - 1, uh[6]] + list(dh * ((n + 1) * N + T - c9 * I)) + list(eh - lam * dh - mu * dh * T)
num = lambda e: sp.expand(sp.fraction(sp.together(sp.expand(e)))[0])
allq = [num(e) for e in eqs + extra]
allq = [e for e in allq if e != 0]
names = [str(T[i, j]) for i in range(m) for j in range(i + 1)] + ["l7", "l8", "lam", "mu"]
used = set().union(*[e.free_symbols for e in allq])
assert {str(v) for v in used} <= set(names), used
sat = num((c9 - 1) * sp.Symbol("l8"))
txt = ",".join(names) + "\n" + prime + "\n" + ",\n".join(str(e).replace("**", "^") for e in allq + [sat]) + "\n"
assert "(" not in txt and ")" not in txt
open(f"A79k{n}_beta1.ms", "w").write(txt)
print(len(allq) + 1, "equations,", len(names), "unknowns")
