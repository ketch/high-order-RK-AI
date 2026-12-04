"""Split of branch beta2 of F(n,7,9) (proof NOTES Sec. 3) by the support of delta on stages 2..8.
beta2: (c_j - c9) delta_j = 0 (j = 2..8) and, from the block relation, A^T delta = 0 on 2..8; delta_9 != 0.
Let m = max{j <= 8 : delta_j != 0}. Since c7 = 1 != c9, m != 7.
  beta2_0: delta_j = 0 for j = 2..8; then (A^T delta)_j = a9j delta9 = 0 gives a9j = 0 (j = 2..8).
  beta2_m: c_m = c9, delta_i = 0 for m < i <= 8, (c_j - c9) delta_j = 0 for j < m, saturate by delta_m.
Reads the first 72 equations (Sp_n(7,9), c7 = 1, E_beta, block relation) of the beta2 file written by
gen_A79_rank.py. Usage: python gen_A79_beta2_split.py n  (in a directory with A79r{,n}_beta2.ms)"""
import sys
import sympy as sp

n = int(sys.argv[1]); tag = "A79r" if n == 1 else f"A79r{n}"
L = open(f"{tag}_beta2.ms").read().strip().split("\n")
names, prime, eqs = L[0], L[1], [l.rstrip(",") for l in L[2:]]
assert len(eqs) == 80 and eqs[-1].replace(" ", "") in ("1*c9*b9-1*b9", "c9*b9-b9", "b9*c9-b9"), eqs[-1]
keep = eqs[:72]
s = 9
c = {i: sp.Symbol(f"c{i}") for i in range(2, s + 1)}
a = {(i, j): sp.Symbol(f"a{i}_{j}") for i in range(3, s + 1) for j in range(2, i)}
b = {i: sp.Symbol(f"b{i}") for i in range(2, s + 1)}
delta = {j: sum((a[(i, j)] * b[i] for i in range(j + 1, s + 1)), sp.Integer(0)) - (1 - c[j]) * b[j] / (n + 1)
         for j in range(2, s + 1)}
# consistency: the dropped lines are (c_j - c9) delta_j
chk = [sp.expand(sp.fraction(sp.together(sp.expand((c[j] - c[9]) * delta[j])))[0]) for j in range(2, 9)]
syms = {v: sp.Symbol(v) for v in names.split(",")}
for e_txt, e in zip(eqs[72:79], chk):
    assert sp.expand(sp.sympify(e_txt.replace("^", "**"), locals=syms) - e) == 0 or \
        sp.expand(sp.sympify(e_txt.replace("^", "**"), locals=syms) + e) == 0
num = lambda e: sp.expand(sp.fraction(sp.together(sp.expand(e)))[0])
sat0 = (c[9] - 1) * b[9]
cases = {"0": ([delta[j] for j in range(2, 9)] + [a[(9, j)] for j in range(2, 9)], sat0)}
for m in [2, 3, 4, 5, 6, 8]:
    ex = [c[m] - c[9]] + [delta[i] for i in range(m + 1, 9)] + [(c[j] - c[9]) * delta[j] for j in range(2, m)]
    cases[str(m)] = (ex, sat0 * delta[m])
for name, (ex, sat) in cases.items():
    ex = [num(e) for e in ex]
    txt = names + "\n" + prime + "\n" + ",\n".join(keep + [str(e).replace("**", "^") for e in ex] + [str(num(sat)).replace("**", "^")]) + "\n"
    assert "(" not in txt and ")" not in txt
    open(f"{tag}_beta2_{name}.ms", "w").write(txt)
    print(name, len(keep) + len(ex) + 1, "equations")
