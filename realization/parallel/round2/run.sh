#!/bin/bash
# Launch one single-threaded job on the workstation in ~/rk_parallel2, pinned to one core, memory-capped (16 GB,
# no swap), detached so that it survives the laptop. Usage: ./run.sh CORE NAME command args...
# Appends "NAME PID CORE date command" to pids.txt (PID of the systemd-run wrapper; written by this launcher only).
core=$1; name=$2; shift 2
cd ~/rk_parallel2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TRIJAC=$HOME/rk_parallel2/trijac_kernel.jl TABDIR=$HOME/rk_parallel2/tables
nohup setsid systemd-run --user --scope -p MemoryMax=16G -p MemorySwapMax=0 taskset -c "$core" "$@" \
  > "logs/run_$name.out" 2>&1 < /dev/null &
echo "$name $! $core $(date +%FT%T) $*" >> pids.txt
