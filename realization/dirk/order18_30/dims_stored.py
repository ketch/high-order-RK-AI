"""dims_stored.py: d_k and dh_k (left and right ends) of stored DIRK methods, with figures/structure/rkstruct.py
(the same routines as realization/erk_dirk_map/profiles.py).  Looks for ends with d_6..d_9 = 5|6,7,9,11 (the ends forced
at order 18 with 30 stages).  Run from the repository root: python3 realization/dirk/order18_30/dims_stored.py"""
import sys
sys.path.insert(0, 'figures/structure'); import rkstruct as R
M_ = 'realization/dirk/'
FILES = [('d19_36a', M_+'order20/methods/s36_p19_first.txt', 36, 19), ('d20_40', M_+'order20/methods/s40_p20_first.txt', 40, 20),
         ('d20_39a', M_+'order20c/methods/s39_p20_first.txt', 39, 20), ('d20_39b', M_+'order20c/methods/s39_p20_second.txt', 39, 20),
         ('d21_45', M_+'order21/methods/s45_p21_first.txt', 45, 21), ('d21_43a', M_+'order21b/methods/s43_p21_first.txt', 43, 21),
         ('d21_43lin', M_+'order21b/methods/s43_linear_p21.txt', 43, 21), ('d22_47lin', M_+'order22/methods/s47_linear_p22.txt', 47, 22),
         ('d22_47', M_+'order22b/methods/s47_p22_first.txt', 47, 22), ('d18_32lin', M_+'order18/methods/lin18_s32_a.txt', 32, 18)]
for name, f, s, p in FILES:
    try:
        R.METHODS[name] = (f, s, p, 'DIRK', 60, ''); M = R.Method(name)
        one = R.zeros(s); one.fill(R.ONE)
        F, E, _, g = R.defect_spaces(M.A, M.c, one, min(p, 2*10), 60)
        Fh, Eh, _, gh = R.defect_spaces(*M.reflected(), min(p, 20), 60)
        print(name, 'd', [len(x) for x in F][:12], 'dh', [len(x) for x in Fh][:12], flush=True)
    except Exception as ex:
        print(name, 'failed:', repr(ex)[:200])
