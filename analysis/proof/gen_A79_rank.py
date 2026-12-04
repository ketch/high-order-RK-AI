"""(A') = F(1,7,9): split of the beta and gamma branches by the rank lemma (analysis/proof/NOTES.md, Sec. 3-4).

Setting: (b,A,c) in Sp_1(7,9) (weight omega = 1-t), irreducible, b9 != 0, c9 != 1. Vectors on stages 2..9:
  delta = A^T b - (1-C) b / 2,   eps = A^T C b - (1-C)(1+2C) b / 6   (both have zero weight; n = 1 shown).
beta  (two-kill vector u = 2 delta + (1-c9) b, u8 = u9 = 0; block 1..7 in Sp_1(6,7)):
      c7 = 1, E_beta: u8 = 0, block D(1)_1:  2 A^T delta + (C - c9) delta = 0  (stages 2..8)
      beta1: eps = lam delta + mu C delta (stages 2..9);   beta2: (C - c9) delta = 0 (stages 2..8)
gamma (u = A^T b, a98 = 0; block 1..7 in Sp_2(6,7)):
      c7 = 1, a98 = 0, block D(1)_2:  6 A^T delta + delta + 2 C delta - 3 eps = 0  (stages 2..8)
      gamma1: A^T delta = mu (C - c9) delta (stages 2..8);   gamma2: (C - c9) delta = 0 (stages 2..8)
Base equations Sp_1(7,9) from analysis/lower_bound/genweight.py (reduced variables c_i, a_i_j (j>=2), b_i);
the saturation polynomial (c9-1)*b9 is written last for msolve -S.
General weight n (F(n,7,9)): delta = A^T b - (1-C)b/(n+1), eps = A^T C b - (1-C)(1+(n+1)C) b/((n+1)(n+2)),
u_beta = (n+1) delta + (1-c9) b, beta relation (n+1) A^T delta + (C - c9) delta = 0, gamma relation
(n+1)(n+2) A^T delta + (n+2)(delta - eps) - (n+1)(1-C) delta = 0 (= (n+1)(n+2) x D(1)_{n+1} defect of A^T b).
Usage: python gen_A79_rank.py [n=1] [prime=1073741827]   (writes A79r_beta1.ms, ... for n = 1 and
A79r{n}_beta1.ms, ... otherwise, in the current directory)"""
import os, subprocess, sys, tempfile
import sympy as sp

n = int(sys.argv[1]) if len(sys.argv) > 1 else 1
prime = sys.argv[2] if len(sys.argv) > 2 else "1073741827"
tag = "A79r" if n == 1 else f"A79r{n}"
omega = ":".join(str(sp.Rational(sp.binomial(n, i) * (-1) ** i, sp.factorial(n))) for i in range(n + 1))
s = 9
here = os.path.dirname(os.path.abspath(__file__))
gw = os.path.join(here, "..", "lower_bound", "genweight.py")
with tempfile.TemporaryDirectory() as d:
    f = os.path.join(d, "base.ms")
    subprocess.run([sys.executable, gw, "7", "9", f, omega, f"char={prime}"], check=True, stdout=subprocess.DEVNULL)
    lines = open(f).read().strip().split("\n")
names, ch, base = lines[0], lines[1], [l.rstrip(",") for l in lines[2:]]
assert ch == prime and len(base) == 63, (ch, len(base))

c = {i: sp.Symbol(f"c{i}") for i in range(2, s + 1)}
a = {(i, j): sp.Symbol(f"a{i}_{j}") for i in range(3, s + 1) for j in range(2, i)}
b = {i: sp.Symbol(f"b{i}") for i in range(2, s + 1)}
lam, mu = sp.symbols("lam mu")
AT = lambda v: {j: sum((a[(i, j)] * v[i] for i in range(j + 1, s + 1)), sp.Integer(0)) for j in range(2, s + 1)}
Atb = AT(b)
delta = {j: Atb[j] - (1 - c[j]) * b[j] / (n + 1) for j in range(2, s + 1)}
AtCb = AT({i: c[i] * b[i] for i in b})
eps = {j: AtCb[j] - (1 - c[j]) * (1 + (n + 1) * c[j]) * b[j] / ((n + 1) * (n + 2)) for j in range(2, s + 1)}
Atd = AT(delta)

bet = lambda j: (n + 1) * Atd[j] + (c[j] - c[9]) * delta[j]
gam = lambda j: (n + 1) * (n + 2) * Atd[j] + (n + 2) * (delta[j] - eps[j]) - (n + 1) * (1 - c[j]) * delta[j]
# identity checks: the block relations are the D(1) defects of the two-kill vectors
u = {j: (n + 1) * delta[j] + (1 - c[9]) * b[j] for j in range(2, s + 1)}
Atu = AT(u)
for j in range(2, s + 1):
    assert sp.expand(bet(j) - (Atu[j] - (1 - c[j]) * u[j] / (n + 1))) == 0
AtAtb = AT(Atb)
for j in range(2, s + 1):
    assert sp.expand(gam(j) - (n + 1) * (n + 2) * (AtAtb[j] - (1 - c[j]) * Atb[j] / (n + 2))) == 0
# u8 = 0 is the old E_beta: (c8 - c9) b8 + (n+1) b9 a98 = 0
assert sp.expand(u[8] - ((c[8] - c[9]) * b[8] + (n + 1) * b[9] * a[(9, 8)])) == 0

st = range(2, 9)  # stages 2..8
cases = {
    "beta1": [c[7] - 1, u[8]] + [bet(j) for j in st]
             + [eps[j] - lam * delta[j] - mu * c[j] * delta[j] for j in range(2, s + 1)],
    "beta2": [c[7] - 1, u[8]] + [bet(j) for j in st]
             + [(c[j] - c[9]) * delta[j] for j in st],
    "gamma1": [c[7] - 1, a[(9, 8)]] + [gam(j) for j in st]
              + [Atd[j] - mu * (c[j] - c[9]) * delta[j] for j in st],
    "gamma2": [c[7] - 1, a[(9, 8)]] + [gam(j) for j in st]
              + [(c[j] - c[9]) * delta[j] for j in st],
}
sat = sp.expand((c[9] - 1) * b[9])
for name, extra in cases.items():
    ex = [sp.expand(sp.fraction(sp.together(sp.expand(e)))[0]) for e in extra]
    ex = [e for e in ex if e != 0]
    newv = [str(v) for v in (lam, mu) if any(e.has(v) for e in ex)]
    v = names + "".join("," + x for x in newv)
    txt = v + "\n" + prime + "\n" + ",\n".join(base + [str(e).replace("**", "^") for e in ex] + [str(sat).replace("**", "^")]) + "\n"
    assert "(" not in txt and ")" not in txt
    open(f"{tag}_{name}.ms", "w").write(txt)
    print(name, len(base) + len(ex) + 1, "equations,", len(v.split(",")), "unknowns")
