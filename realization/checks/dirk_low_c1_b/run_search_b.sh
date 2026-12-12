#!/bin/bash
# Check B: one search job on one core, 8 GB cap, single-threaded.
# usage: run_search_b.sh CORE A11 SEED TLIMIT NSTART TAG
CORE=$1; A11=$2; SEED=$3; TL=$4; NS=$5; TAG=$6
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
export NUMBA_CACHE_DIR=$HOME/rk_dirk_lowc1_chkB/numba_cache_$TAG
ulimit -v 8388608
exec taskset -c $CORE $HOME/rk_search/venv/bin/python3 search_b.py 8 8 $A11 $NS $SEED $TL runs/$TAG
