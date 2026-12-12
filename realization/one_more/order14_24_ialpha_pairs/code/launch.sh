#!/bin/sh
# usage: launch.sh CPU NAME cmd args...   (runs in ~/rk_o14_ialpha_pairs, detached, memory capped)
cpu=$1; name=$2; shift 2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
nohup setsid bash -c "cd $HOME/rk_o14_ialpha_pairs && exec systemd-run --user --scope -p MemoryMax=16G -p MemorySwapMax=0 taskset -c $cpu $*" > $HOME/rk_o14_ialpha_pairs/logs/$name.log 2>&1 < /dev/null &
echo "$! $cpu $name $(date +%FT%T)" >> $HOME/rk_o14_ialpha_pairs/pids.txt
echo "launched $name pid $!"
