#!/bin/bash
# run_cs1.sh CORE : chain_s1_test on stored plays and random plays
cd ~/rk_checks/pair_bound_b/R/realization/checks/pair_bound_b || exit 1
ulimit -v 8000000
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
PY=~/rk_gamesearch2/venv/bin/python
for f in ../../constants_diag/res2/wm22.json ../../game_search/res/s24_B20.json ../../game_search/res/mac20.json ../../game_search/res/s29_B20.json; do
  echo "== $f (every position)"; taskset -c $1 $PY -B chain_s1_test.py $f 1 1
done > logs/cs1_plays.log 2>&1
for K in 12 16 20; do echo "== random plays K=$K"; taskset -c $1 $PY -B chain_s1_test.py $K 7 4; done > logs/cs1_random.log 2>&1
