"""Profiles of the order 18-21 records, where the DIRK of order p+2 has as many stages as the explicit record of order p
(run from the repository root; log logs/profiles_high.log)."""
import sys
sys.path.insert(0, 'realization/erk_dirk_map')
import profiles as P
M_ = "realization/"
L = [("erk18_39", M_ + "../search/solutions/s39_p18_realization_first.txt", 39, 18, "explicit", 100),
     ("dirk20_39", M_ + "dirk/order20c/methods/s39_p20_first.txt", 39, 20, "DIRK", 100),
     ("erk19_43", M_ + "../search/solutions/s43_p19_realization_first.txt", 43, 19, "explicit", 100),
     ("dirk21_43", M_ + "dirk/order21b/methods/s43_p21_first.txt", 43, 21, "DIRK", 100)]
for t in L:
    r = P.analyse(*t)
    print(t[0], "gap %.1e / %.1e" % r["gap"]); print("  d ", r["d"]); print("  dh", r["dh"]); print("  c1 cn a11 ann", r["c1"], r["cn"], r["a11"], r["ann"])
