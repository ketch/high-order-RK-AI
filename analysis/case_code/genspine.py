# Spine-tree (Butcher 1985 (1.3)-type) system for msolve, optionally with sum(b)=1. Scaled: (m!/z) b.(word c) - 1.
import sys, itertools, math, sympy as sp
p, s, ch, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
withb1 = int(sys.argv[5]) if len(sys.argv) > 5 else 1
a = {(i, j): sp.Symbol(f"x{i}y{j}") for i in range(s) for j in range(i)}
b = [sp.Symbol(f"w{i}") for i in range(s)]
A = sp.zeros(s, s)
for (i, j), v in a.items(): A[i, j] = v
c = [sp.expand(sum(A[i, j] for j in range(s))) for i in range(s)]
eqs = [sp.expand(sum(b) - 1)] if withb1 else []
cache = {(): c}
for m in range(2, p + 1):
    for w in itertools.product("AC", repeat=m - 2):
        z = 1
        for k, chh in enumerate(w):
            if chh == "C": z *= (k + 2)
        v = cache[w[:-1]] if w else None
        if w:
            v = [sp.expand(sum(A[i, j] * v[j] for j in range(i))) for i in range(s)] if w[-1] == "A" else [sp.expand(c[i] * v[i]) for i in range(s)]
            cache[w] = v
        else:
            v = c
        eqs.append(sp.expand(sp.Rational(math.factorial(m), z) * sum(bi * x for bi, x in zip(b, v)) - 1))
vs = list(a.values()) + b
print(len(eqs), "equations", len(vs), "unknowns")
open(out, "w").write(",".join(map(str, vs)) + "\n" + str(ch) + "\n" + ",\n".join(str(e).replace("**", "^") for e in eqs) + "\n")
