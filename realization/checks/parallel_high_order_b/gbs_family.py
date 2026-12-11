"""Side check: widths of the GBS family quoted in parentheses in the author's Section 5.1 table.
GBS(2,4,..,p') (even p') and oddGBS(1,3,..,p') (odd p'); orders checked here modulo a prime (all trees)."""
import sympy
import trees
import graph
import gbs

q = sympy.prevprime(1 << 26)
T = trees.gen_trees(16)
fam = {}
for pp in range(9, 25):
    ns = list(range(2, pp + 1, 2)) if pp % 2 == 0 else list(range(1, pp + 1, 2))
    A, b = gbs.gbs_tableau(ns)
    if pp <= 15:
        f = trees.check_mod(A, b, T, pp, q, count_order=pp + 1)
        order_ok = (not any(f[1:pp + 1])) and f[pp + 1] > 0
    else:
        order_ok = 'not tested'
    dep = graph.deps_of(A)
    d = 1 + max(graph.levels(dep))
    fam[pp] = (dep, d)
    print("family member p'=%d ns=%s s=%d depth=%d order exactly p' mod q: %s" % (pp, ns, len(b), d, order_ok), flush=True)
CL = {'s23_p10_d11': (10, 11, [3, 3, 3, 2, 2]), 's32_p12_d12': (12, 12, [4, 3, 3, 3, 3]),
      's30_p12_d14': (12, 14, [3, 3, 3, 3, 3]), 's37_p13_d13': (13, 13, [4, 4, 3, 3, 3]),
      's41_p14_d14': (14, 14, [4, 4, 4, 4, 3]), 's51_p15_d15': (15, 15, [4, 4, 4, 4, 4]),
      's57_p16_d16': (16, 16, [5, 4, 4, 4, 4]), 's65_p17_d17': (17, 17, [5, 5, 4, 4, 4]),
      's71_p18_d18': (18, 18, [5, 5, 5, 5, 4]), 's83_p19_d19': (19, 19, [5, 5, 5, 5, 5]),
      's92_p20_d20': (20, 20, [6, 5, 5, 5, 5])}
for name, (p, d0, cl) in CL.items():
    mine = []
    for D in range(d0, d0 + 5):
        best = None
        for pp, (dep, d) in fam.items():
            if pp >= p and d <= D:
                w, st, _ = graph.least_width(dep, D)
                best = w if best is None else min(best, w)
        mine.append(best)
    print(name, 'GBS family W(D), D=%d..%d:' % (d0, d0 + 4), mine, 'claimed', cl, 'AGREE' if mine == cl else 'DISAGREE')
