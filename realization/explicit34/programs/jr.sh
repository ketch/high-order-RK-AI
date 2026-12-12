#!/bin/bash
# jr.sh CORE LIMIT LOG script args...: detached Julia job in ~/rk_explicit34/w on one core, 16G resident cap, PID in ~/rk_explicit34/pids.txt
core=$1; lim=$2; log=$3; shift 3
cd ~/rk_explicit34/w
[ -e "$log" ] && { echo "$log exists"; exit 1; }
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=1
nohup setsid systemd-run --user --scope -p MemoryMax=16G -p MemorySwapMax=0 timeout $lim taskset -c $core $HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns "$@" > $log 2>&1 < /dev/null &
echo "$! core=$core log=w/$log cmd=$* start=$(date +%FT%T)" >> ~/rk_explicit34/pids.txt
echo $!
