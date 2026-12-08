#!/bin/bash
# chainw.sh CORE in.jsonl LINE marks.json|- FIRST NAME: high precision (iawhp.jl), then the tableau (build_ia.py); one detached job
core=$1; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=1 NUMBA_NUM_THREADS=1
ulimit -v 16000000; m=$4; [ "$m" = "-" ] && m=""
[ -e logs/build_$6.log ] && { echo exists; exit 1; }
nohup setsid timeout 3000 taskset -c $core bash -c "$HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns iawhp.jl $2 $3 data/$6.json $m && $PYTHON -u build_ia.py data/$6.json $5 methods/$6.txt" > logs/build_$6.log 2>&1 < /dev/null &
echo "$! core $core chainw $*" | tee -a pids.txt
