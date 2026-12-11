#!/bin/bash
# launch.sh CORE NAME ARGS... : run julia run.jl ARGS on CORE, 32 GB cap, log NAME.log, pid in NAME.pid
cd $HOME/rk_chk_o14b1_a
core=$1; name=$2; shift 2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
nohup setsid systemd-run --user --scope -p MemoryMax=32G -p MemorySwapMax=0 /usr/bin/time -v taskset -c $core $HOME/.juliaup/bin/julia --project=jlenv "$@" > $name.log 2>&1 < /dev/null &
echo $! > $name.pid
