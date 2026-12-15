"""Check B: construction(p) of figures/stage_bounds.py (unchanged, extracted with ast) against the closed-form
recursion and CLAIM.md's formula (counts.py), for p = A..B. usage: python3 construction_cmp.py A B"""
import sys

from counts import load_construction, total_cgpt, total_rec

a, b = int(sys.argv[1]), int(sys.argv[2])
construction = load_construction()
for p in range(a, b + 1):
    c = construction(p)
    assert c == total_rec(p, "written") == total_cgpt(p, "written"), (p, c)
print("construction(p) == closed form == CLAIM.md formula (as written) for p = %d..%d [X]" % (a, b), flush=True)
