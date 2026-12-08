#!/bin/bash
# later.sh HH:MM CORE LIMIT LOG script args...: like jl.sh (../explicit8), but the job begins at the given time today; until then the process sleeps. PID (process group) recorded.
at=$1; core=$2; lim=$3; log=$4; shift 4; [ -e "$log" ] && { echo "$log exists"; exit 1; }
w=$(( $(date -d "$at" +%s) - $(date +%s) )); [ $w -ge 0 ] || { echo "time $at is over"; exit 1; }
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=1; ulimit -v 2500000
nohup setsid bash -c 'sleep $0; exec timeout $1 taskset -c $2 $HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns "${@:3}"' $w $lim $core "$@" > $log 2>&1 < /dev/null &
echo "$! core $core from $at $log $*" | tee -a pids.txt
