#!/bin/sh
# usage: launch.sh CORE CAP_KB NAME COMMAND...
# Runs COMMAND (by sh -c) pinned to CORE, single-threaded, under ulimit -v CAP_KB, detached from the ssh session;
# log in logs/NAME.log (with /usr/bin/time -v at the end); PID appended to pids.txt in this folder.
R=$HOME/rk_o14_round8_pencil
core=$1; cap=$2; name=$3; shift 3
nohup setsid taskset -c $core /usr/bin/time -v sh -c "ulimit -v $cap; . $R/env.sh; cd $R; $*" > $R/logs/$name.log 2>&1 < /dev/null &
echo "$! $name core$core $(date -Is) :: $*" >> $R/pids.txt
echo "$! $name"
