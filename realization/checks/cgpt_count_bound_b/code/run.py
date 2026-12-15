"""Check B driver: build the construction of PROOF.md modulo P, compare the stage count with counts.py, test the order.

usage: python3 run.py VARIANT FREEKIND PMIN PMAX NTREE SERIES_PMAX [SEED]
  VARIANT: written | refined;  FREEKIND (refined only): generic | eval
  tree test (all rooted trees up to order p+1) for p <= NTREE - 1; series test (two random systems) for p <= SERIES_PMAX.
"""
import sys
import time

from build import ModP, build_method, Fail
from counts import total_rec
from verify import series_order, tree_test

P = 2147483629          # prime < 2^31


def main():
    variant, freekind = sys.argv[1], sys.argv[2]
    a, b, NT, SP = map(int, sys.argv[3:7])
    seed0 = int(sys.argv[7]) if len(sys.argv) > 7 else 0
    for p in range(a, b + 1):
        t0 = time.time()
        for attempt in range(5):
            try:
                K = ModP(P, 1000 * p + seed0 + attempt)
                meth, bvec, st = build_method(p, variant, freekind, K)
                break
            except Fail as ex:
                print("p=%d attempt %d: Fail(%s)" % (p, attempt, ex), flush=True)
        else:
            raise SystemExit("p=%d: no success in 5 attempts" % p)
        A = [row + [0] * (meth.S - len(row)) for row in meth.A]
        S = meth.S
        expect = total_rec(p, variant)
        t1 = time.time()
        line = "p=%d %s/%s stages=%d formula=%d %s D(n)=%d n2=%d free(dense)=%d slope_checks=%d b_fail=%d lin_b_fail=%d" % (
            p, variant, freekind, S, expect, "OK" if S == expect else "MISMATCH", st["D"], st["n2"], st["free"],
            st["slope_checks"], st["b_fail"], st["lin_b_fail"])
        fr = st["fronts"]
        line += " fronts(q,K',f,triangular,nulldim,role)=%s" % (fr if p <= 16 else "%d fronts, roles %s" % (
            len(fr), {ro: sum(1 for x in fr if x[5] == ro) for ro in ("free", "auto", "final")}))
        if p + 1 <= NT:
            fails = tree_test(A, bvec, p + 1, P)
            ok = not any(fails[:p]) and fails[p] > 0
            line += " trees<=%d fails=%s %s" % (p + 1, fails, "ORDER_OK" if ok else "ORDER_BAD")
        if p <= SP:
            orders = [series_order(A, bvec, p, P, sd) for sd in (1, 2)]
            line += " series_orders=%s %s" % (orders, "SERIES_OK" if orders == [p, p] else "SERIES_BAD")
            # negative control: change two entries of the last row, keeping its row sum
            A2 = [list(r) for r in A]
            A2[S - 1][0] = (A2[S - 1][0] + 1) % P
            A2[S - 1][1] = (A2[S - 1][1] - 1) % P
            oc = series_order(A2, bvec, p, P, 1)
            line += " perturbed_series_order=%d" % oc
        line += " build=%.1fs total=%.1fs" % (t1 - t0, time.time() - t0)
        print(line, flush=True)


if __name__ == "__main__":
    main()
