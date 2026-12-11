#!/bin/bash
cd ~/rk_chk_eff_a/chkb
ulimit -v 4000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
files=$(sed "s|^|../eo/methods/|" ../list54.txt)
/usr/bin/time -v taskset -c 8 python3 check_methods.py $files
