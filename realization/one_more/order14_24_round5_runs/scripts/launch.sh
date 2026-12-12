#!/bin/sh
# usage: launch.sh CORE NAME COMMAND...   (COMMAND run by sh -c, pinned to CORE, logged to logs/NAME.log)
cd $HOME/rk_o14_round5_runs && . ./env.sh
core=$1; name=$2; shift 2
nohup setsid taskset -c $core /usr/bin/time -v sh -c ". $HOME/rk_o14_round5_runs/env.sh; $*" > logs/$name.log 2>&1 < /dev/null &
echo "$! $name core$core $(date -Is) :: $*" >> pids.txt
echo "$! $name"
