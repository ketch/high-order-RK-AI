"""Compare the msolve inputs of lower7/ with checker B's own implementation (effb.py) at random points mod P.

For a beta-eliminated file elim_s{s}_p{p}[_d1|_lin][_P65521].ms: variables c_i (i >= 2), a_i_j (j >= 2), b_i (i >= 2)
with a_i1 = c_i - sum_{j>=2} a_ij and b_1 = 1 - sum b_i.  At a random point the multiset of the file's equation
values must equal the multiset of effb's residuals (beta eliminated with the pivot rows u o ., orders 2..p) plus,
for d1, the s components of b^T (A + C - I).  For a beta-kept file sys_*.ms the z variables are beta on the trees
of order 2..p-1; their order is taken from ../../effective_order/trees.py (only for the labels)."""
import sys, os, random, re
from collections import Counter
from fractions import Fraction
import effb
from effb import Fp, residuals, trees, order, cuts, is_cat, gamma

def parse_ms(fn):
    with open(fn) as fh:
        txt = fh.read()
    lines = txt.split("\n", 2)
    names = lines[0].strip().split(",")
    P = int(lines[1].strip())
    assert "(" not in lines[2] and ")" not in lines[2] and "-" not in lines[2]
    idx = {n: k for k, n in enumerate(names)}
    polys = []
    for ps in lines[2].replace("\n", "").split(","):
        ps = ps.strip()
        if not ps: continue
        terms = []
        for tm in ps.split("+"):
            coef = 1; mon = []
            for f in tm.split("*"):
                if f[0].isdigit():
                    coef = int(f); assert 0 <= coef < P, coef
                else:
                    if "^" in f:
                        v, ex = f.split("^"); mon.append((idx[v], int(ex)))
                    else:
                        mon.append((idx[f], 1))
            terms.append((coef, mon))
        polys.append(terms)
    return names, P, polys

def evalp(poly, pt, P):
    tot = 0
    for coef, mon in poly:
        x = coef
        for k, ex in mon:
            x = x * pow(pt[k], ex, P) % P
        tot += x
    return tot % P

def tableau(names, val, s, P):
    Fp.P = P
    c = [Fp(0)] + [Fp(val[f"c{i}"]) for i in range(2, s + 1)]
    A = [[Fp(0)] * s for _ in range(s)]
    for i in range(3, s + 1):
        for j in range(2, i):
            A[i - 1][j - 1] = Fp(val[f"a{i}_{j}"])
    for i in range(2, s + 1):
        A[i - 1][0] = c[i - 1] - sum((A[i - 1][j] for j in range(1, i - 1)), Fp(0))
    if "b1" in val:
        b = [Fp(val[f"b{i}"]) for i in range(1, s + 1)]
    else:
        bb = [Fp(val[f"b{i}"]) for i in range(2, s + 1)]
        b = [Fp(1) - sum(bb, Fp(0))] + bb
    return A, b, c

def d1_values(A, b, c, s):
    return [(sum((b[i] * A[i][j] for i in range(s)), Fp(0)) + b[j] * c[j] - b[j]).v for j in range(s)]

def compare_elim(fn, s, p, d1, lin, npts=2, seed=1):
    names, P, polys = parse_ms(fn)
    rng = random.Random(seed)
    ok = True
    for _ in range(npts):
        pt = [rng.randrange(P) for _ in names]
        val = dict(zip(names, pt))
        mine_file = Counter(evalp(q, pt, P) for q in polys)
        A, b, c = tableau(names, val, s, P)
        out, _, _ = residuals(A, b, p, form="beta", lin=lin, one=Fp(1), zero=Fp(0), frac=Fp)
        vals = [r.v for n in out if n >= 2 for t, r in out[n]]
        assert all(r.v == 0 for t, r in out[1])
        if d1: vals += d1_values(A, b, c, s)
        vals = Counter(v for v in vals if v != 0)   # the generator drops identically zero equations
        mine_file = Counter({k: m for k, m in mine_file.items() if k != 0})
        same = vals == mine_file
        ok &= same
        print(f"  {os.path.basename(fn)}: {len(names)} unknowns, {len(polys)} equations in file, "
              f"{sum(vals.values())} own nonzero residuals; multisets equal: {same}", flush=True)
    return ok

if __name__ == "__main__":
    D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../effective_order/lower7")
    jobs = [("elim_s5_p6.ms", 5, 6, False, False), ("elim_s6_p6.ms", 6, 6, False, False),
            ("elim_s7_p7_lin.ms", 7, 7, False, True), ("elim_s7_p7.ms", 7, 7, False, False),
            ("elim_s7_p7_d1.ms", 7, 7, True, False), ("elim_s7_p7_d1_P65521.ms", 7, 7, True, False)]
    sel = sys.argv[1:]
    for fn, s, p, d1, lin in jobs:
        if sel and fn not in sel: continue
        compare_elim(os.path.join(D, fn), s, p, d1, lin)
