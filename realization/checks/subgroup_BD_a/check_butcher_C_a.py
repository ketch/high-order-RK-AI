"""Checker a: C(2) defects of the conjugate of e by explicit Euler, split by m (number of extra subtrees in (387c))."""
from fractions import Fraction as F
import check_butcher_a as cb
from treelib_a import *
L, N, TR, E = cb.L, cb.N, cb.TR, cb.E
euler = rk_character([[F(0)]], [F(1)], L, N)
al = mult(mult(euler, E, TR), inverse(euler, L, N), TR)
d = cb.C_book_defects(al, 2, N)
print("C(2) defects of Euler-conjugate of e: total %d; value-type %d; bracket with m=0: %d; bracket with m>=1: %d"
      % (len(d), sum(1 for x in d if x[0] == "value"), sum(1 for x in d if x[0] == "bracket" and not x[2]),
         sum(1 for x in d if x[0] == "bracket" and x[2])))
print("first m>=1 defect:", [x for x in d if x[0] == "bracket" and x[2]][:2])
print("alpha values (., [.], [[.]], [.,.]):", [str(al[t]) for t in ((), ((),), (((),),), ((), ()))])
