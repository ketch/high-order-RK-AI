#!/bin/bash
# usage (on the workstation): code/launch_sing.sh CPU MEM LOG script.sing
W=$HOME/rk_o14_qi_B1_b
cpu=$1; mem=$2; log=$3; shift 3
nohup setsid bash -c "cd $W && exec systemd-run --user --scope -q -p MemoryMax=$mem -p MemorySwapMax=0 taskset -c $cpu /usr/bin/time -v $HOME/rk_proofcheck/sing/bin/Singular -q $*" > $W/logs/$log 2>&1 < /dev/null &
echo "$! $log $(date +%F_%T)" >> $W/pids.txt
