#!/bin/bash
# High-precision refinement (hi/hp_newton.py, 220 digits) of the three order-11 methods, on CPU 8 once
# the run_new.sh pilot there (subshell pid 2725268) has finished. Output ~/rk_search/p11/cert/.
ulimit -v 16000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1
while kill -0 2725268 2>/dev/null; do sleep 30; done
cd ~/rk_search/search
C=~/rk_search/p11/cert
for f in s21_p11_nsgeo_rad21_k23 s21_p11_nsgeo_rad21_k81 s23_p11_nsgeo_lob23_k8; do
  taskset -c 8 nice -n 10 ../venv/bin/python -u hi/hp_newton.py $C/$f.txt 220 40 > $C/hp_$f.log 2>&1
done
echo done > $C/HP_DONE
