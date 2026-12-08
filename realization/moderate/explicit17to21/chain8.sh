#!/bin/bash
# chain8.sh CORE in.jsonl LINE marks.json NAME [w1 w2]: e8hp.jl, then build_ia.py (K = 7, 8; K = 10 with FIRST=first.json:method); one detached job
core=$1; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=1 NUMBA_NUM_THREADS=1
ulimit -v 16000000; [ -e logs/build_$5.log ] && { echo exists; exit 1; }
nohup setsid timeout 3000 taskset -c $core bash -c "$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns e8hp.jl $2 $3 data/$5.json $4 $6 $7 && $PYTHON -u build_ia.py data/$5.json ${FIRST:--} methods/$5.txt" > logs/build_$5.log 2>&1 < /dev/null &
echo "$! core $core chain8 $*" | tee -a pids.txt
