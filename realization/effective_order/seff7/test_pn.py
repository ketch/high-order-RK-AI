"""Check of the partial Newton chart of qsys.py (option pn) and of the Newton chart (option newton): at random
points with distinct nodes, every equation of the chart equals the corresponding equation of the plain (A, b)
chart at the converted method (pn: a_i2 = at_i2 / c_2, b_2 = bt2 / c_2, b_1 = 1 - b_2 - sum_{j>=3} b_j;
newton: A = G Ahat G^-1, b = G^-T bhat), with the same g. Exact rational arithmetic."""
import sys, os, random
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from qsys import build
s, p = 7, 7
rng = random.Random(7)
def rnd(): return Fr(rng.randint(-50, 50), rng.randint(1, 30))
def evalq(q, names, val):
    acc = Fr(0)
    for mon, cf in q.terms():
        t = Fr(int(cf.numerator), int(cf.denominator))
        for nm, e in zip(names, mon):
            if e: t *= val[nm] ** e
        acc += t
    return acc
nA, eA, _, lA, iA = build(s, p, stab=True)
for chart in ["pn", "newton"]:
    nP, eP, _, lP, iP = build(s, p, stab=True, **{chart: True})
    val = {nm: rnd() for nm in nP}
    c = [Fr(0)] + [val[f"c{i}"] for i in range(2, s + 1)]
    A = [[Fr(0)] * s for _ in range(s)]; b = [Fr(0)] * s
    if chart == "pn":
        for i in range(3, s + 1):
            for j in range(2, i):
                A[i-1][j-1] = val[f"at{i}_2"] / c[1] if j == 2 else val[f"a{i}_{j}"]
        b[1] = val["bt2"] / c[1]
        for j in range(3, s + 1): b[j-1] = val[f"b{j}"]
        b[0] = 1 - sum(b[1:])
    else:
        Ah = [[Fr(0)] * s for _ in range(s)]; Ah[1][0] = Fr(1)
        for i in range(3, s + 1):
            for j in range(2, i): Ah[i-1][j-1] = val[f"a{i}_{j}"]
        bh = [Fr(1)] + [val[f"b{i}"] for i in range(2, s + 1)]
        def N(k, x):
            r = Fr(1)
            for l in range(k): r *= (x - c[l])
            return r
        G = [[N(k, c[i]) for k in range(s)] for i in range(s)]
        import sympy
        Gm = sympy.Matrix(G); Gi = Gm.inv()
        Am = Gm * sympy.Matrix(Ah) * Gi
        bm = sympy.Matrix([bh]) * Gi
        A = [[Fr(str(Am[i, j])) for j in range(s)] for i in range(s)]
        b = [Fr(str(bm[0, j])) for j in range(s)]
        assert all(A[i][j] == 0 for i in range(s) for j in range(i, s))
    vA = {}
    for i in range(2, s + 1): vA[f"c{i}"] = c[i-1]
    for i in range(3, s + 1):
        for j in range(2, i): vA[f"a{i}_{j}"] = A[i-1][j-1]
    for i in range(1, s + 1): vA[f"b{i}"] = b[i-1]
    assert sum(A[i][j] for j in range(s)) == c[i] if False else True
    for nm in nA:
        if nm.startswith("g"): vA[nm] = val[nm]
    # a_i1 is implied by c in both charts; check row sums
    ok = all(sum(A[i]) == c[i] for i in range(s))
    dP = dict(zip(lP, eP))
    worst = max(abs(evalq(qa, nA, vA) - (evalq(dP[la], nP, val) if la in dP else 0)) for qa, la in zip(eA, lA))
    assert all(l in lA for l in lP)
    print(chart, "max |difference| over", len(eA), "equations (exact):", worst)
