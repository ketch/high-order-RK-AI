#!/bin/bash
# NonlinearSolve-vs-MINPACK calibration: 8 workers on the manager's allocation, 3 GB memory cap each.
cores=(17 18 20 21 23 25 26 27)
for w in 0 1 2 3 4 5 6 7; do
  nohup systemd-run --user --scope --quiet -p MemoryMax=3G \
    taskset -c ${cores[$w]} nice -n 10 ~/rk_qs/alt_worker.sh $w 8 25 4000 > /dev/null 2>&1 &
done
