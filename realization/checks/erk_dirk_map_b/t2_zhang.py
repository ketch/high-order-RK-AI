"""Task 2: Zhang's DIRK (10,11): all rooted-tree order conditions through order 11 in high precision, from the exact
export in external/RKResearch (read-only); type O at both ends; profiles; negative control (perturbed entries).
Usage: python3 t2_zhang.py [dps]"""
import sys, os, time
import mpmath as mp
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
import rkb

DPS = int(sys.argv[1]) if len(sys.argv) > 1 else 300
mp.mp.dps = DPS


def rooted_trees(nmax):
    """Trees as nonincreasing tuples of child indices; returns list of (order, children, gamma) and per-order lists."""
    trees = [(1, (), 1)]
    by_order = {1: [0]}

    def forests(m, maxidx):
        """Nonincreasing tuples of tree indices (<= maxidx) with total order m (trees of order < current)."""
        if m == 0:
            yield ()
            return
        for i in range(maxidx, -1, -1):
            o = trees[i][0]
            if o <= m:
                for rest in forests(m - o, i):
                    yield (i,) + rest

    for n in range(2, nmax + 1):
        by_order[n] = []
        cur = len(trees)
        for f in forests(n - 1, cur - 1):
            g = n
            for i in f:
                g *= trees[i][2]
            trees.append((n, f, g))
            by_order[n].append(len(trees) - 1)
    return trees, by_order


def defects(A, b, trees, nmax):
    n = len(b)
    one = np.array([mp.mpf(1)] * n, dtype=object)
    Ag = []
    out = {}
    for idx, (o, ch, gam) in enumerate(trees):
        if o > nmax:
            break
        g = one.copy()
        for i in ch:
            g = g * Ag[i]
        Ag.append(A.dot(g))
        out.setdefault(o, []).append(rkb.dot(b, g) - mp.mpf(1) / gam)
    return out


def main():
    t0 = time.time()
    trees, by_order = rooted_trees(11)
    counts = [len(by_order[k]) for k in range(1, 12)]
    print("rooted trees per order 1..11:", counts, "total through 10:", sum(counts[:10]))
    assert counts == [1, 1, 2, 4, 9, 20, 48, 115, 286, 719, 1842]
    A, b, c_exp, roots, res11 = rkb.zhang_exact()
    n = len(b)
    print("dps =", DPS, "; roots k, r8, r9 =", [mp.nstr(r, 20) for r in roots])
    c = A.dot(np.array([mp.mpf(1)] * n, dtype=object))
    print("max |A1 - exported nodes| =", rkb.fmt(max(abs(x - y) for x, y in zip(c, c_exp))))
    # compare with the stored 80-digit file used by the note
    As, bs = rkb.read_method(rkb.R / "erk_dirk_map/methods/zhang_dirk_s11_p10.txt")
    dA = max(abs(As[i, j] - A[i, j]) for i in range(n) for j in range(n))
    db = max(abs(bs[i] - b[i]) for i in range(n))
    print("stored file erk_dirk_map/methods/zhang_dirk_s11_p10.txt vs exact: max |dA| = %s, max |db| = %s" % (rkb.fmt(dA), rkb.fmt(db)))
    print("diagonal:", [mp.nstr(A[i, i], 8) for i in range(n)])
    print("c:", [mp.nstr(x, 8) for x in c])
    print("b:", [mp.nstr(x, 8) for x in b])
    print("implicit stages (a_ii != 0):", [i + 1 for i in range(n) if A[i, i] != 0],
          "; explicit stages:", [i + 1 for i in range(n) if A[i, i] == 0])
    print("type O at start: a_11 = %s, c_1 = %s, row 1 of A zero: %s" % (A[0, 0], c[0], all(A[0, j] == 0 for j in range(n))))
    print("type O at end: a_nn = %s, column n of A zero: %s, c_n - 1 = %s" % (
        A[n - 1, n - 1], all(A[i, n - 1] == 0 for i in range(n)), rkb.fmt(c[n - 1] - 1)))
    D = defects(A, b, trees, 11)
    for o in range(1, 12):
        m = max(abs(x) for x in D[o])
        nbad = sum(1 for x in D[o] if abs(x) > mp.mpf(10) ** -50)
        print("order %2d: %4d trees, max |defect| = %s, trees with |defect| > 1e-50: %d" % (o, len(D[o]), rkb.fmt(m, 3), nbad))
    bushy = 11 * sum(bi * ci ** 10 for bi, ci in zip(b, c)) - 1
    print("11 sum b c^10 - 1 = %s ; exported exact value (evaluated) = %s" % (mp.nstr(bushy, 20), mp.nstr(res11[0], 20)))
    # profiles
    for side, tri in (("L", rkb.left_triple), ("R", rkb.right_triple)):
        P = rkb.profile(*tri(A, b), 10, mp.mpf(10) ** -60)
        g = lambda key: (rkb.fmt(min([x[0] for x in P[key] if x[0] is not None] or [1])), rkb.fmt(max(x[1] for x in P[key])))
        print("%s: d_0..d_10 = %s ; gaps G %s F %s pivots %s" % (side, P["d"], g("gapG"), g("gapF"), g("gapP")))
        print("   pivots of F_k:", P["piv"], "\n   combined orders:", rkb.combined_orders(P["piv"], n))
    # negative controls
    for (i, j, eps) in [(5, 2, mp.mpf(10) ** -30), (8, 8, mp.mpf(10) ** -30), (3, 0, mp.mpf(10) ** -12)]:
        A2 = A.copy()
        A2[i, j] = A2[i, j] + eps
        D2 = defects(A2, b, trees, 10)
        print("negative control a_%d%d += %s: max |defect| per order 1..10: %s" % (
            i + 1, j + 1, mp.nstr(eps, 3), [rkb.fmt(max(abs(x) for x in D2[o]), 2) for o in range(1, 11)]))
    b2 = b.copy()
    b2[4] += mp.mpf(10) ** -30
    D2 = defects(A, b2, trees, 10)
    print("negative control b_5 += 1e-30: max |defect| per order 1..10: %s" % [rkb.fmt(max(abs(x) for x in D2[o]), 2) for o in range(1, 11)])
    # write the method at 120 digits
    out = rkb.R / "checks/erk_dirk_map_b/methods/zhang_dirk_s11_p10_exact120.txt"
    if not out.exists():
        with open(out, "w") as f:
            f.write("# D. K. Zhang's real DIRK, order 10, 11 stages; evaluated by check B (t2_zhang.py) at %d digits from his exact export\n" % DPS)
            f.write("# external/RKResearch/ai-generated/research/causal-profile-reduction/dirk-order10-eleven-real-coefficients.json; printed to 120 digits\n")
            f.write("# all 1205 rooted-tree conditions through order 10: max defect %s (at %d digits)\n" % (
                rkb.fmt(max(max(abs(x) for x in D[o]) for o in range(1, 11)), 3), DPS))
            for i in range(n):
                for j in range(i + 1):
                    if A[i, j] != 0:
                        f.write("a %d %d %s\n" % (i + 1, j + 1, mp.nstr(A[i, j], 120)))
            for i in range(n):
                f.write("b %d %s\n" % (i + 1, mp.nstr(b[i], 120)))
    print("time %.1f s" % (time.time() - t0))


if __name__ == "__main__":
    main()
