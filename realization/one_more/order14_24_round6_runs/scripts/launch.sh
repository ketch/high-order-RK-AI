#!/bin/sh
# usage: launch.sh CORE NAME COMMAND...
# Runs COMMAND (by sh -c) pinned to CORE, single-threaded, under ulimit -v 32 GiB, detached from the ssh
# session; log in logs/NAME.log (with /usr/bin/time -v at the end); PID appended to pids.txt in this folder.
R=$HOME/rk_o14_round6_iib
core=$1; name=$2; shift 2
nohup setsid taskset -c $core /usr/bin/time -v sh -c "ulimit -v 33554432; . $R/env.sh; $*" > $R/logs/$name.log 2>&1 < /dev/null &
echo "$! $name core$core $(date -Is) :: $*" >> $R/pids.txt
echo "$! $name"
