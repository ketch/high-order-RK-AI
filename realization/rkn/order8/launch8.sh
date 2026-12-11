#!/bin/bash
# launch8.sh LOG cmd args...  (detached; PID appended to pids.txt)
log=$1; shift
cd ~/rk_rkn_o8
nohup setsid "$@" > $log 2>&1 < /dev/null &
echo "$! $(date +%F_%T) $*" >> ~/rk_rkn_o8/pids.txt
echo launched $!
