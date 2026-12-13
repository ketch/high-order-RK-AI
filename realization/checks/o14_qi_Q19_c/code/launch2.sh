#!/bin/bash
# launch2.sh CPU NAME SCRIPT ARGS...  (detached, pinned, memory-capped; log in ~/rk_o14_qi_Q19_c/logs/NAME.log)
cpu=$1; name=$2; script=$3; shift 3
D=~/rk_o14_qi_Q19_c
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
nohup setsid bash -c "cd $D && exec systemd-run --user --scope -q -p MemoryMax=16G -p MemorySwapMax=0 taskset -c $cpu $HOME/.juliaup/bin/julia --project=env $script $*" > $D/logs/$name.log 2>&1 < /dev/null &
echo "$! $name" >> $D/pids.txt
