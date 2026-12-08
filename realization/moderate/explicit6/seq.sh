#!/bin/bash
# seq.sh CORE LIMIT FILE: the commands of FILE one after the other (lines "LOG script.jl args..."), each with the time limit; detached, one core, 16 GB cap, PID recorded
core=$1; lim=$2; f=$3; export core lim f OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=1; ulimit -v 16000000
nohup setsid taskset -c $core bash -c 'while read -r log rest; do [ -z "$log" ] && continue; [ -e "$log" ] && continue; timeout $lim $HOME/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns $rest > $log 2>&1 < /dev/null; done < $f' > /dev/null 2>&1 < /dev/null &
echo "$! core $core seq $f" | tee -a pids.txt
