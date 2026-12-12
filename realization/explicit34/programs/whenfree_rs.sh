#!/bin/bash
# whenfree.sh CORE [ENV=VAL ..] -- jr.sh-arguments (without CORE): waits until none of my jobs runs on CORE, then starts rs.sh CORE ...
core=$1; shift; envs=()
while [ "$1" != "--" ]; do envs+=("$1"); shift; done; shift
cd ~/rk_explicit34/w
while ps -u ketch -o args= | grep -v grep | grep -q "taskset -c $core "; do sleep 20; done
env "${envs[@]}" ./rs.sh $core "$@"
