#!/bin/bash
# launch.sh CORE FILE: start q.sh on CORE under an 8 GB resident-memory cap, detached; record the PID.
core=$1; file=$2
cd ~/rk_seff7_search
tag=$(basename $file .q)
nohup setsid systemd-run --user --scope -p MemoryMax=8G -p MemorySwapMax=0 bash q.sh $core $file > runs/queue_${tag}_c${core}.out 2>&1 < /dev/null &
echo "$! core=$core file=$file $(date +%FT%T)" >> pids.txt
