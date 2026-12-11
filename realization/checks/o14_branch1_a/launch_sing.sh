#!/bin/bash
# launch_sing.sh CORE NAME SCRIPT : Singular on CORE, 32 GB cap, log NAME.log, pid in NAME.pid
cd $HOME/rk_chk_o14b1_a
core=$1; name=$2; script=$3
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nohup setsid systemd-run --user --scope -p MemoryMax=32G -p MemorySwapMax=0 /usr/bin/time -v taskset -c $core $HOME/rk_proofcheck/sing/bin/Singular -q $script > $name.log 2>&1 < /dev/null &
echo $! > $name.pid
