"""Checker A, part 3: exhaustive enumeration of second parts after open15 at e = 16..19 (the levels of the order 34-40
recipes), compared with the DP of recipes.second_parts.  python3 check_dp3.py"""
import time
import recipes as R
from check_dp2 import brute_second, cmp
for e, nmax in ((16, 47), (17, 53), (18, 61), (19, 69)):
    t0 = time.time(); B = brute_second("open15", e, nmax); D = R.second_parts("open15", e, nmax); keys, bad = cmp(B, D)
    print("second open15 e=%d n<=%d (R0<=%d): %d keys, %d disagreements, least R0 %s (%.1f s)" % (e, nmax, nmax+15, len(keys), len(bad), min(k[0] for k in keys)+15 if keys else None, time.time()-t0), flush=True)
    for k in bad[:10]: print("   ", k, B.get(k), D.get(k, (None,))[0])
