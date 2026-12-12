#!/bin/bash
# launch.sh CORE QUEUEFILE: run the commands of QUEUEFILE (one per line) one after another, detached, on one core,
# 16 GB resident cap, single-threaded. Each command's output goes to logs/<name>.log (name = first word of the line),
# with /usr/bin/time -v appended to logs/<name>.time. The launcher PID is appended to ~/rk_chk_cgpt3337_b/pids.txt.
core=$1; q=$2; W=$HOME/rk_chk_cgpt3337_b
cd $W || exit 1
nohup setsid systemd-run --user --scope -p MemoryMax=16G -p MemorySwapMax=0 taskset -c $core bash $W/code/runqueue.sh $W/$q > $W/logs/queue_$(basename $q).out 2>&1 < /dev/null &
echo "$! core=$core queue=$q start=$(date +%FT%T)" >> $W/pids.txt
echo $!
