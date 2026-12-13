#!/bin/sh
# Reruns every computation of this check (laptop, sympy only; total about 15 s). Run from code/.
set -e
for f in c1_special c1b_eta c2_p4 c3_gb c4_levels c4b_alpha_sub c5_d4 c5b_lemma1 c6_misc c7_testP; do
  python3 $f.py >| ../logs/$f.log
done
