#!/bin/bash
# usage: runsearch.sh core p L nstarts seed tag
cd ~/rk_chk_p9_b; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; ulimit -v 16000000
taskset -c $1 python3 -u search.py $2 $3 $4 $5 out_$6 > search_$6.log 2>&1
