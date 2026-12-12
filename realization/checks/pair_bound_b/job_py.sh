#!/bin/bash
# job_py.sh CORE NAME CMD...   run one python job on one core (8 GB cap, single-threaded), output logs/NAME.log
cd ~/rk_checks/pair_bound_b/R/realization/checks/pair_bound_b || exit 1
CORE=$1; NAME=$2; shift 2
ulimit -v 8000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
/usr/bin/time -f "%e s %M KB" taskset -c $CORE "$@" > logs/$NAME.log 2>&1
