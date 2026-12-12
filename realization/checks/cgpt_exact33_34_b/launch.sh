#!/bin/bash
# launch.sh CORE QUEUEFILE: run the queue detached on one core (taskset), 16 GB resident cap, single-threaded.
# The launcher PID is appended to ~/rk_chk_cgpt3334_b/pids.txt (this check's own folder).
core=$1; q=$2; W=$HOME/rk_chk_cgpt3334_b
nohup setsid bash -c "cd $W && exec systemd-run --user --scope -p MemoryMax=16G -p MemorySwapMax=0 taskset -c $core bash $W/code/runqueue.sh $W/$q" > $W/logs/queue_$(basename $q).out 2>&1 < /dev/null &
echo "$! core=$core queue=$q start=$(date +%FT%T)" >> $W/pids.txt
echo $!
