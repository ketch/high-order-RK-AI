#!/bin/bash
cd ~/rk_chk_p9_b; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; ulimit -v 16000000
taskset -c 57 python3 -u followup.py 9 8 1 12 out_d9_long 22 14 34 24 > follow_d9.log 2>&1
