#!/bin/bash
# launch.sh CORE FILE: start q.sh on CORE under an 8 GB resident-memory cap, detached; PID recorded in pids.txt
# of this folder (rk_seff7_rep on the workstation).
core=$1; file=$2
D="$HOME/rk_seff7_rep"
tag=$(basename $file .q)
nohup setsid systemd-run --user --scope -p MemoryMax=8G -p MemorySwapMax=0 bash -c "cd $D && exec bash $D/q.sh $core $D/$file" > $D/runs/queue_${tag}_c${core}.out 2>&1 < /dev/null &
echo "$! core=$core file=$file $(date +%FT%T)" >> $D/pids.txt
