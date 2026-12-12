#!/bin/bash
# usage (on the workstation, from the work folder): ./launch.sh CPU TAG job1 job2 ...   (see run_core.sh)
cd "$(dirname "$0")"
nohup setsid ./run_core.sh "$@" > logs/$2.out 2>&1 < /dev/null &
echo "$! $1 $2 $(date +%FT%T)" >> pids.txt
