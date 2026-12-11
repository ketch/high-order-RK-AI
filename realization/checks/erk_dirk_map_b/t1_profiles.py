"""Task 1: dimension profiles d_k, dh_k and combined orders per stage of the paired ERK / DIRK records.
Usage: python3 t1_profiles.py [pairindex ...]   (indices into rkb.PAIRS; default all)."""
import sys, time
import mpmath as mp
import numpy as np
sys.path.insert(0, __import__("os").path.dirname(__file__))
import rkb

mp.mp.dps = 150
TOL = mp.mpf(10) ** -40


def analyse(key, path, kmax):
    t0 = time.time()
    A, b = rkb.read_method(path)
    n = len(b)
    c = A.dot(np.array([mp.mpf(1)] * n, dtype=object))
    diag = [A[i, i] for i in range(n)]
    explicit = all(x == 0 for x in diag)
    print("== %s  %s  n=%d  %s" % (key, path.relative_to(rkb.ROOT), n, "explicit" if explicit else "DIRK"))
    print("   a_11=%s c_1=%s a_nn=%s c_n-1=%s  zero diagonal entries at stages %s" % (
        rkb.fmt(diag[0]), rkb.fmt(c[0]), rkb.fmt(diag[-1]), rkb.fmt(c[-1] - 1),
        [i + 1 for i in range(n) if diag[i] == 0] if not explicit else "all"))
    res = {}
    for side, tri in (("L", rkb.left_triple), ("R", rkb.right_triple)):
        P = rkb.profile(*tri(A, b), kmax, TOL)
        co = rkb.combined_orders(P["piv"], n)
        res[side] = (P, co)
        accG = min([g[0] for g in P["gapG"] if g[0] is not None])
        rejG = max([g[1] for g in P["gapG"]])
        accF = min([g[0] for g in P["gapF"] if g[0] is not None] or [mp.mpf(1)])
        rejF = max([g[1] for g in P["gapF"]])
        accP = min([g[0] for g in P["gapP"] if g[0] is not None] or [mp.mpf(1)])
        rejP = max([g[1] for g in P["gapP"]])
        print("   %s d_0..d_%d = %s" % (side, kmax, ",".join(map(str, P["d"]))))
        print("   %s gaps: G accepted>=%s rejected<=%s | F accepted>=%s rejected<=%s | pivots accepted>=%s rejected<=%s" % (
            side, rkb.fmt(accG), rkb.fmt(rejG), rkb.fmt(accF), rkb.fmt(rejF), rkb.fmt(accP), rkb.fmt(rejP)))
        print("   %s combined orders: %s" % (side, ",".join(map(str, co))))
    print("   time %.1f s" % (time.time() - t0))
    sys.stdout.flush()
    return res, n


def main():
    idx = [int(a) for a in sys.argv[1:]] or list(range(len(rkb.PAIRS)))
    for ip in idx:
        p, ek, dk = rkb.PAIRS[ip]
        print("\n######## pair ERK (%d, s) / DIRK (%d, s+1)" % (p, p + 2))
        E = {k: analyse(k, rkb.ERK[k], p + 1) for k in ek}
        D = {k: analyse(k, rkb.DIRK[k], p + 2) for k in dk}
        for ke, (re, ne) in E.items():
            for kd, (rd, nd) in D.items():
                for side in "LR":
                    de, dd = re[side][0]["d"], rd[side][0]["d"]
                    diffs = [(k, de[k], dd[k + 1]) for k in range(p) if de[k] != dd[k + 1]]
                    print("   compare %s/%s side %s: d_k(ERK) vs d_(k+1)(DIRK), k<=p-1: %s; DIRK d_(p+1)=%d, ERK d_(p-1)=%d; sums %d vs %d" % (
                        ke, kd, side, "all equal" if not diffs else "differ at (k, ERK, DIRK) " + str(diffs),
                        dd[p + 1], de[p - 1], sum(de[:p]), sum(dd[1:p + 1])))
                    co_e, co_d = re[side][1], rd[side][1]
                    # same index i: DIRK order = ERK order + 1 ?
                    mism = [i + 1 for i in range(ne) if co_e[i] != 99 and co_d[i] != co_e[i] + 1]
                    print("     stage-wise (same index, from this end) DIRK = ERK+1 fails at stages %s (of %d)" % (mism, ne))


if __name__ == "__main__":
    main()
