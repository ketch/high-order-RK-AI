#!/bin/bash
# scipy MINPACK timing arm: starts 0-199 of stepanov15_p10 on CPU 44 (manager allocation), nice 10,
# concurrent with the geodesic NS run on CPUs 32-33.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 JAX_PLATFORMS=cpu
export XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1"
cd ~/rk_search/search/structured_ns
taskset -c 44 nice -n 10 ../../venv/bin/python scipy_arm.py stepanov15_p10 0 200 2000 ~/rk_search/calib_ns_scipy > ~/rk_search/calib_ns_scipy_stdout.txt 2>&1
echo done > ~/rk_search/calib_ns_scipy/ALL_DONE
