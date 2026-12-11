"""Negative controls for compare_ms_b.py: the comparison must fail for a wrong pairing."""
import os
from compare_ms_b import compare_elim
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../effective_order/lower7")
print("d1 file compared without D(1):", compare_elim(os.path.join(D, "elim_s7_p7_d1.ms"), 7, 7, False, False, npts=1))
print("general file compared as linear:", compare_elim(os.path.join(D, "elim_s7_p7.ms"), 7, 7, False, True, npts=1))
print("(6,6) file compared as (6,5)+...:", compare_elim(os.path.join(D, "elim_s6_p6.ms"), 6, 5, False, False, npts=1))
