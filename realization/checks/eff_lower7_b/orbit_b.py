"""Checker B: linear functionals of log alpha that are constant on the orbit {exp(ad B)(.) : B in g_{>=2}}
(truncated at degree 7), computed exactly over Q from random integer B, and evaluated at stored methods.
The abelian invariants (annihilator of [g,g]) are a subspace; this computes the whole annihilator of the orbit span."""
import os, glob, random
from fractions import Fraction
import mpmath as mp
import lie_b
from lie_b import TL, IDX, DEG, PMAX, bracket, nullspace_Q, unit, log_char, br_rows_Q
from effb import elementary, gamma
from test_methods_b import load

rng = random.Random(11)
samples = []
for _ in range(70):
    B = [Fraction(rng.randint(-5, 5)) if 2 <= DEG[k] <= PMAX - 1 else Fraction(0) for k in range(len(TL))]
    term = [Fraction(v) for v in unit(())]
    acc = [Fraction(0)] * len(TL)
    for j in range(1, PMAX):
        term = [x / j for x in bracket(B, term, Fraction(0))]
        acc = [a + x for a, x in zip(acc, term)]
    samples.append(acc)
brQ = br_rows_Q()
ann_orb, ann_ab, dims = {}, {}, []
for n in range(1, PMAX + 1):
    cols = [k for k in range(len(TL)) if DEG[k] == n]
    rows = [[s[k] for k in cols] for s in samples if any(s[k] for k in cols)]
    ann_orb[n] = (cols, nullspace_Q(rows, len(cols)) if rows else [[Fraction(int(i == j)) for i in range(len(cols))] for j in range(len(cols))])
    rows = [[r[k] for k in cols] for r in brQ if any(r[k] for k in cols)]
    ann_ab[n] = (cols, nullspace_Q(rows, len(cols)) if rows else [[Fraction(int(i == j)) for i in range(len(cols))] for j in range(len(cols))])
    dims.append((n, len(cols), len(cols) - len(ann_orb[n][1]), len(ann_orb[n][1]), len(ann_ab[n][1])))
print("degree n, T_n, dim orbit span_n, #functionals constant on orbit, #abelian:")
for d in dims: print("  ", d)
print("totals: constant on orbit", sum(d[3] for d in dims), " abelian", sum(d[4] for d in dims))
# conditions per order (T_n - T_{n-1}, n >= 3; 1 at n = 1, 2) vs linear ones
T = [len(lie_b.trees(n)) for n in range(1, PMAX + 1)]
conds = [1, 1] + [T[n - 1] - T[n - 2] for n in range(3, PMAX + 1)]
print("conditions per order:", conds, " linear in log alpha:", [d[3] for d in dims],
      " nonlinear:", [c - d[3] for c, d in zip(conds, dims)])
# abelian functionals are contained in the orbit annihilator (each abelian phi vanishes on the samples)
ok = all(sum(phi[i] * s[cols[i]] for i in range(len(cols))) == 0 for n in ann_ab for cols, B in [ann_ab[n]] for phi in B for s in samples)
print("abelian functionals vanish on the orbit samples:", ok)

mp.mp.dps = 60
one, zero = mp.mpf(1), mp.mpf(0)
frac = lambda x: mp.mpf(x.numerator) / x.denominator
def defects(X, ann):
    out = []
    for n in range(1, PMAX + 1):
        cols, basis = ann[n]
        m = zero
        for phi in basis:
            v = sum((frac(phi[i]) * X[cols[i]] for i in range(len(cols))), zero) - (frac(phi[0]) if n == 1 else 0)
            m = max(m, abs(v))
        out.append(mp.nstr(m, 2))
    return out
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../effective_order/methods")
A5 = [[Fraction(0)] * 5 for _ in range(5)]
A5[1][0] = Fraction(1, 5); A5[2][1] = Fraction(2, 5); A5[3][0] = Fraction(3, 16); A5[3][2] = Fraction(5, 16)
A5[4][0] = Fraction(1, 4); A5[4][2] = Fraction(-5, 4); A5[4][3] = Fraction(2)
b5 = [Fraction(1, 6), 0, 0, Fraction(2, 3), Fraction(1, 6)]
meths = [("Butcher 1969 (5,5)", [[frac(Fraction(x)) for x in r] for r in A5], [frac(Fraction(x)) for x in b5])]
for pat in ("s6_p6_eff_p6test_[1-4].txt", "s8_p7_eff_*.txt"):
    for f in sorted(glob.glob(os.path.join(D, pat))):
        meths.append((os.path.basename(f),) + load(f))
for name, A, b in meths:
    _, alpha = elementary(A, b, TL, one, zero)
    X = log_char(alpha, one, zero)
    A2 = [r[:] for r in A]; A2[-1][1] += mp.mpf("1e-3")
    _, alpha2 = elementary(A2, b, TL, one, zero)
    X2 = log_char(alpha2, one, zero)
    print(f"{name}: all orbit-constant functionals, max defect per degree 1..7: {defects(X, ann_orb)}; perturbed: {defects(X2, ann_orb)}", flush=True)
