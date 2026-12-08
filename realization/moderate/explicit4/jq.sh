#!/bin/bash
# jq.sh CORE FILE: runs the lines of FILE one after the other (detached, one core, 16 GB cap). Line: LOG [VAR=value ...] script.jl args...
core=$1; f=$2; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=1; ulimit -v 16000000
export core f
nohup setsid bash -c 'while read -r log rest; do [ -z "$log" ] && continue; [ -e "$log" ] && { echo "$log exists" >> jq_errors.txt; continue; }; vars=""; set -- $rest; while [[ "$1" == *=* ]]; do vars="$vars $1"; shift; done; env $vars taskset -c $core $HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns "$@" > $log 2>&1 < /dev/null; done < $f' > /dev/null 2>&1 < /dev/null &
echo "$! core $core queue $f" | tee -a pids.txt
