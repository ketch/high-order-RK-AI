#!/bin/bash
# Export the two buildable order-11 designs (2000 starts, 3 fast-path references each), CPUs 32 and 33.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 JAX_PLATFORMS=cpu
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
ulimit -v 16000000
cd ~/rk_search/search/structured_ns
taskset -c 32 nice -n 10 ../../venv/bin/python -u export_design.py lob17_p11_o12333_q4_seq3451122345_u012 2000 3 --nojax --module=designs_hi > ~/rk_search/p11/export_lob17.log 2>&1 &
taskset -c 33 nice -n 10 ../../venv/bin/python -u export_design.py lob18_p11_o123334_q4445555555_seq3451122345_u012 2000 3 --nojax --module=designs_hi > ~/rk_search/p11/export_lob18.log 2>&1 &
wait
echo done > ~/rk_search/p11/EXPORT_DONE
