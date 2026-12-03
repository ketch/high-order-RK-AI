#!/bin/bash
# 25 workers on the manager's allocation; 4 GB memory cap each; survives the ssh session (setsid, nohup).
cores=(17 18 19 20 21 22 23 24 25 26 27 28 29 30 31 54 55 56 57 58 59 60 61 62 63)
for w in $(seq 0 24); do
  nohup setsid systemd-run --user --scope --quiet -p MemoryMax=4G \
    taskset -c ${cores[$w]} nice -n 10 ~/rk_qs/ns12_worker.sh $w 25 > /dev/null 2>&1 < /dev/null &
done
