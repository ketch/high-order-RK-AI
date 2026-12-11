#!/bin/bash
cd ~/rk_chk_eff_a
ulimit -v 8000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
M=eo/methods
for job in "s6_p6_eff_p6test_1.txt 6 all" "s6_p6_eff_p6test_3.txt 6 all" "s7_p7_eff_cat_p7s7C_1.txt 7 cat" "s11_p9_eff_vpcat_p9s11r20_1.txt 9 cat" "s12_p9_eff_d1cat_p9s12r20_1.txt 9 cat" "s12_p9_eff_c3k4_p9s12_br7_1.txt 9 all"; do
  set -- $job
  echo "=== $job  $(date)"
  /usr/bin/time -f "time %e s, maxrss %M KB" taskset -c 8 python3 indep.py $M/$1 $2 $3 60
done
echo ALLDONE
