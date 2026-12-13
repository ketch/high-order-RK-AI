#!/bin/bash
# usage: run_lines.sh CPU ARGS...   (one single-threaded job, memory capped)
cd ~/rk_cuts_IQ_b
CPU=$1; shift
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
exec systemd-run --user --scope -q -p MemoryMax=4G -p MemorySwapMax=0 taskset -c $CPU venv/bin/python "$@"
