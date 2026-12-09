#!/bin/bash
# Launch one psearch.jl worker on the workstation, pinned to one core, memory-capped, detached.
# Usage (in ~/rk_parallel): ./launch.sh CORE NAME psearch-arguments...
# Writes run_NAME.out (stdout/stderr) and appends "NAME PID CORE" to pids.txt (one line per launch,
# written by this script only, never by the workers).
core=$1; name=$2; shift 2
cd ~/rk_parallel
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TRIJAC=~/rk_parallel/trijac_kernel.jl TABDIR=~/rk_parallel/tables
nohup setsid systemd-run --user --scope -p MemoryMax=3G -p MemorySwapMax=0 \
  taskset -c "$core" ~/.juliaup/bin/julia -t1 --project=$HOME/rk_julia/jlenv_ns psearch.jl "$@" \
  > "run_$name.out" 2>&1 < /dev/null &
echo "$name $! $core $(date +%FT%T)" >> pids.txt
