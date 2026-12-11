"""Compare the beta-kept msolve inputs sys_s{s}_p{p}[_d1].ms of lower7/ with checker B's own conditions at random
points mod P.  z_k = beta on the trees of order 2..p-1, listed by order and then by repr (the order used in the
generator; same canonical tuples as effb.trees)."""
import os, random
from collections import Counter
from fractions import Fraction
from effb import Fp, trees, cuts, gamma, elementary
from compare_ms_b import parse_ms, evalp, tableau, d1_values

def raw(A, b, p, beta):
    tl = [t for n in range(1, p + 1) for t in trees(n)]
    _, alpha = elementary(A, b, tl, Fp(1), Fp(0))
    out = []
    for t in tl:
        tot = Fp(0)
        for (forest, trunk), m in cuts(t).items():
            x = Fp(1)
            for u in forest: x = x * alpha[u]
            x = x * (Fp(1) if trunk is None else beta.get(trunk, Fp(0)))
            y = Fp(1)
            for u in forest: y = y * beta.get(u, Fp(0))
            y = y * (Fp(1) if trunk is None else Fp(Fraction(1, gamma(trunk))))
            tot = tot + m * (x - y)
        out.append(tot.v)
    return out

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../effective_order/lower7")
for fn, s, p, d1 in [("sys_s4_p5.ms", 4, 5, False), ("sys_s5_p6.ms", 5, 6, False), ("sys_s7_p7_d1.ms", 7, 7, True)]:
    names, P, polys = parse_ms(os.path.join(D, fn))
    rng = random.Random(7)
    pt = [rng.randrange(P) for _ in names]
    val = dict(zip(names, pt))
    A, b, c = tableau(names, val, s, P)
    bt = [t for n in range(2, p) for t in trees(n)]
    beta = {t: Fp(val[f"z{k}"]) for k, t in enumerate(bt)}
    assert sum(1 for n in names if n.startswith("z")) == len(bt)
    mine = raw(A, b, p, beta) + (d1_values(A, b, c, s) if d1 else [])
    mine = Counter(v for v in mine if v != 0)
    fil = Counter(v for v in (evalp(q, pt, P) for q in polys) if v != 0)
    print(f"{fn}: {len(names)} unknowns, {len(polys)} equations; multisets equal: {mine == fil}")
