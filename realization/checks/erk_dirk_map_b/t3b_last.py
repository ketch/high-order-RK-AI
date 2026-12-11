"""Extra: Riemann-Liouville fit of the row of stage n-1 (left end). Usage: python3 t3b_last.py"""
import sys, os
import mpmath as mp
sys.path.insert(0, os.path.dirname(__file__))
import rkb, t3_rl
mp.mp.dps = 150
cases = [("Zhang (10,11)", rkb.zhang_exact()[:2], 10)]
for key, p in [("d14f", 14), ("d16f", 16)]:
    cases.append((key, rkb.read_method(rkb.DIRK[key]), p))
cases.append(("e12s (ERK)", rkb.read_method(rkb.ERK["e12s"]), 12))
for name, (A, b), p in cases:
    n = len(b)
    Ar, Dr, zr = rkb.left_triple(A, b)
    P = rkb.profile(Ar, Dr, zr, p + 1, mp.mpf(10) ** -40)
    co = rkb.combined_orders(P["piv"], n)
    m = n - 1
    f = t3_rl.row_fit(Ar, Dr, zr, P, co, m)
    if f["dimrow"] != 1:
        print(name, "stage", m, "k", f["k"], "row space dim", f["dimrow"]); continue
    print("%s stage %d: k = %d, al = %s, xi = %s, misfit %s (%d checks); c_m + 2 a_mm - 1 = %s; c_m = %s" % (
        name, m, f["k"], mp.nstr(f["al"], 10), mp.nstr(f["xi"], 10), rkb.fmt(f["mis"]), f["nchk"],
        rkb.fmt(Dr[m - 1] + 2 * Ar[m - 1, m - 1] - 1), mp.nstr(Dr[m - 1], 8)))
