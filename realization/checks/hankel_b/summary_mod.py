"""Checks the closed formulas for the generic profiles and prints dims, W and strata tables (both primes)."""
import profiles_mod as PM
P1, P2 = 2147483647, 998244353
for prime in (P1, P2):
    print("==== prime", prime)
    for p in range(5, 11):
        for kind, f in (("generic", lambda j, k: 1 if k == 0 else min(2 ** (j + 1) - 1, 2 ** k)),
                        ("S1", lambda j, k: min(2 ** j, 2 ** k))):
            res = PM.run(p, kind, 2, 100 + p, prime, verbose=False)
            for dim, prof, W, arg in res:
                bad = [(jk, r) for jk, r in prof.items() if r != f(*jk)]
                print("p=%d %-7s dim=%3d W=%2d formula %s %s" % (p, kind, dim, W, "holds" if not bad else "FAILS", bad[:5]))
    for p in (7, 8, 9):
        for kind in ("S2", "S3", "S4", "S5", "zero"):
            res = PM.run(p, kind, 2, 200 + p, prime, verbose=False)
            dims = set(r[0] for r in res); Ws = set(r[2] for r in res)
            profs = set(tuple(sorted(r[1].items())) for r in res)
            print("p=%d %-5s dim=%s W=%s distinct profiles=%d" % (p, kind, dims, Ws, len(profs)))
    # strata tables at p = 9: anti-diagonal j+k = 8 and selected entries
    for kind in ("S2", "S3", "S4"):
        dim, prof, W, arg = PM.run(9, kind, 1, 300, prime, verbose=False)[0]
        print("p=9 %s antidiagonal j=1..7:" % kind, [prof[(j, 8 - j)] for j in range(1, 8)],
              "r(3,3)=%d r(4,4)=%d r(5,3)=%d" % (prof[(3, 3)], prof[(4, 4)], prof[(5, 3)]))
        for j in range(9):
            print("   j=%d " % j + " ".join("%3d" % prof[(j, k)] for k in range(9 - j)))
