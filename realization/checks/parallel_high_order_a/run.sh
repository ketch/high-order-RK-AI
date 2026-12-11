#!/bin/bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
ulimit -v 16000000
cd ~/rk_par_ho_chkA/realization/checks/parallel_high_order_a
exec taskset -c $1 ~/rk_par_ho/venv/bin/python roles.py ../../parallel/high_order ${@:2}
