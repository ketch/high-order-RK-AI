"""Basic tests of effb.py: tree counts, e*e = e^2, Butcher's 1969 (5,5) method (exact rationals)."""
from fractions import Fraction as F
from effb import trees, cuts, gamma, order, residuals, is_cat
print("T_n:", [len(trees(n)) for n in range(1, 9)])
print("caterpillars:", [sum(is_cat(t) for t in trees(n)) for n in range(1, 9)])
# e*e = e^2 (exact flow at step 2h), all trees of order <= 7
e = lambda t: F(1, gamma(t))
bad = 0
for n in range(1, 8):
    for t in trees(n):
        tot = F(0)
        for (forest, trunk), m in cuts(t).items():
            x = F(1)
            for u in forest: x *= e(u)
            x *= 1 if trunk is None else e(trunk)
            tot += m * x
        bad += tot != 2 ** n * e(t)
print("e*e != e^2 at", bad, "trees of order <= 7")
A = [[F(0)] * 5 for _ in range(5)]
A[1][0] = F(1, 5); A[2][1] = F(2, 5); A[3][0] = F(3, 16); A[3][2] = F(5, 16)
A[4][0] = F(1, 4); A[4][2] = F(-5, 4); A[4][3] = F(2)
b = [F(1, 6), F(0), F(0), F(2, 3), F(1, 6)]
for form in ("beta", "g"):
    for p in (5, 6):
        out, ch, _ = residuals(A, b, p, form=form, one=F(1), zero=F(0), frac=lambda x: x)
        nz = {n: sum(1 for t, r in out[n] if r != 0) for n in out}
        print(form, "p =", p, "residual counts per order", {n: len(out[n]) for n in out}, "nonzero:", nz)
    if form == "beta":
        print("  beta on orders 2-4:", {t: str(v) for t, v in ch.items() if 2 <= order(t) <= 4} if t else None)
