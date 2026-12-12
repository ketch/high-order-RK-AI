#!/bin/bash
# usage (on the workstation, from the work folder): ./launch_ns.sh CPU TAG job1 job2 ...   (see run_ns.sh)
cd "$(dirname "$0")"
nohup setsid ./run_ns.sh "$@" > logs/$2.out 2>&1 < /dev/null &
echo "$! $1 $2 $(date +%FT%T)" >> pids.txt
