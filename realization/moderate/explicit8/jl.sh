#!/bin/bash
# jl.sh CORE LIMIT LOG script args...: detached Julia job on one core, 2.5 GB cap, PID recorded
core=$1; lim=$2; log=$3; shift 3
[ -e "$log" ] && { echo "$log exists"; exit 1; }
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=1
ulimit -v 2500000
nohup setsid timeout $lim taskset -c $core $HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns "$@" > $log 2>&1 < /dev/null &
echo "$! core $core $log $*" | tee -a pids.txt
