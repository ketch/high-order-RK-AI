#!/bin/bash
# Start a job script on a core after another job (given by its exact PID) has ended (workstation, ~/rk_parallel).
# Usage: ./chain.sh WAITPID CORE NAME SCRIPT
# The waiting loop runs detached; the script then runs memory-capped and pinned; "NAME PID CORE" is appended to
# pids.txt by this launcher (PID = the waiting bash, which becomes the parent of the job's scope).
waitpid=$1; core=$2; name=$3; script=$4
cd ~/rk_parallel
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TRIJAC=~/rk_parallel/trijac_kernel.jl TABDIR=~/rk_parallel/tables
nohup setsid bash -c "while kill -0 $waitpid 2>/dev/null; do sleep 10; done; systemd-run --user --scope -p MemoryMax=4G -p MemorySwapMax=0 taskset -c $core bash $script" \
  > "run_$name.out" 2>&1 < /dev/null &
echo "$name $! $core $(date +%FT%T) chain-after-$waitpid" >> pids.txt
