#!/bin/bash
# usage: launch.sh TAG [ENV=VAL ...] -- q.sh-args...   ; starts q.sh detached and records its PID in pids.txt
cd ~/rk_seff7_check_b || exit 1
tag=$1; shift
envs=()
while [ "$1" != "--" ]; do envs+=("$1"); shift; done; shift
nohup setsid env "${envs[@]}" ./q.sh "$@" > runs/q_$tag.out 2>&1 < /dev/null &
echo "$! $tag $(date +%T) $*" >> pids.txt
echo "$! $tag"
