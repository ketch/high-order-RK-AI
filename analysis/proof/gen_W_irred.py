"""Is W(A) = {u : u ⊥ (w c / lambda_w - C^|w| c) for non-pure-C words |w| <= q-2} zero for every irreducible
r-stage tableau?  (Weight-free input for Lemma Rank, proof NOTES Sec. 2c.)  Reduced coordinates c_i (i >= 2),
a_ij (2 <= j < i).  W(A) != 0 iff all (r-1)x(r-1) minors of the constraint matrix vanish.  Irreducible iff some
(r-1)x(r-1) minor of the module matrix [w c, |w| <= r-2] (stages 2..r) is nonzero.
Writes msolve files Wirr_{q}{r}_{k}.ms: (all constraint minors = 0) + (z * module minor k - 1 = 0), one per
module minor k; W(A) = 0 on irreducible tableaux iff all of them are empty.
Usage: python gen_W_irred.py q r [prime]"""
import itertools, sys
import sympy as sp

q, r = int(sys.argv[1]), int(sys.argv[2]); prime = sys.argv[3] if len(sys.argv) > 3 else "1073741827"
cs = {i: sp.Symbol(f"c{i}") for i in range(2, r + 1)}
a = {(i, j): sp.Symbol(f"a{i}_{j}") for i in range(3, r + 1) for j in range(2, i)}
A = sp.zeros(r, r)
for (i, j), v in a.items(): A[i - 1, j - 1] = v
for i in range(2, r + 1): A[i - 1, 0] = cs[i] - sum(A[i - 1, j] for j in range(1, i - 1))
c = sp.Matrix([0] + [cs[i] for i in range(2, r + 1)]); C = sp.diag(*c); t = sp.Symbol("t")
words = lambda L: [w for k in range(0, L + 1) for w in itertools.product("AC", repeat=k)]
def apply(w):
    v, poly = c, t
    for op in reversed(w):
        v = (A if op == "A" else C) * v
        poly = sp.integrate(poly, (t, 0, t)) if op == "A" else t * poly
    return v, sp.Poly(poly, t).LC()
cons = []
for w in words(q - 2):
    if set(w) <= {"C"}: continue
    v, lam = apply(w); cons.append([sp.expand(v[i] / lam - (C ** len(w) * c)[i]) for i in range(1, r)])
mod = [[sp.expand(apply(w)[0][i]) for i in range(1, r)] for w in words(r - 2)]
M, Mo = sp.Matrix(cons), sp.Matrix(mod)
mins = lambda X: [sp.expand(sp.numer(sp.together(X.extract(list(rr), list(range(r - 1))).det())))
                  for rr in itertools.combinations(range(X.rows), r - 1)]
cm = [m for m in mins(M) if m != 0]; mm = [m for m in mins(Mo) if m != 0]
names = [str(v) for v in cs.values()] + [str(v) for v in a.values()] + ["z"]
for k, m in enumerate(mm):
    txt = ",".join(names) + "\n" + prime + "\n" + ",\n".join(str(e).replace("**", "^") for e in cm + [sp.expand(sp.Symbol("z") * m - 1)]) + "\n"
    assert "(" not in txt
    open(f"Wirr_{q}{r}_{k}.ms", "w").write(txt)
print(f"(q,r)=({q},{r}): {M.rows} constraint rows, {len(cm)} nonzero constraint minors, {len(mm)} module minors -> files")
