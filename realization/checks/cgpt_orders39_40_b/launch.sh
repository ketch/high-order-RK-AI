#!/bin/bash
# launch.sh CORE QUEUEFILE: run the commands of QUEUEFILE (one per line) one after another, detached, on one core,
# 16 GB resident cap, single-threaded. Output of each command: logs/<name>.log, /usr/bin/time -v in logs/<name>.time.
# The launcher PID is appended to pids.txt in the workstation folder of this check.
core=$1; q=$2; W=$HOME/rk_chk_cgpt3940_b
nohup setsid systemd-run --user --scope -p MemoryMax=16G -p MemorySwapMax=0 taskset -c $core bash $W/code/runqueue.sh $W/$q > $W/logs/queue_$(basename $q).out 2>&1 < /dev/null &
echo "$! core=$core queue=$q start=$(date +%FT%T)" >> $W/pids.txt
echo $!
