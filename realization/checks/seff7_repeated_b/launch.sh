#!/bin/bash
# usage: launch.sh TAG CORE ITEM...   starts q.sh detached; PID recorded in ~/rk_checks/seff7_repeated_b/pids.txt
d=$HOME/rk_checks/seff7_repeated_b
tag=$1; shift
nohup setsid bash -c "cd $d && exec ./q.sh \"\$@\"" q "$@" > $d/runs/q_$tag.out 2>&1 < /dev/null &
echo "$! $tag $(date +%T) $*" >> $d/pids.txt
echo "$! $tag"
