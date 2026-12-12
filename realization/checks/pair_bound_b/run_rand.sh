#!/bin/bash
# run_rand.sh CORE K SEED NPLAYS POLICY [--special]
cd ~/rk_checks/pair_bound_b/R/realization/checks/pair_bound_b || exit 1
ulimit -v 8000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
taskset -c $1 ~/rk_gamesearch2/venv/bin/python -B rand_pair_search.py $2 $3 $4 rand_hits 2 $5 $6 > logs/rand_K$2_s$3_$5$6.log 2>&1
