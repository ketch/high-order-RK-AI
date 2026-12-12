#!/bin/bash
# usage: wait_launch.sh PID CPU TAG job1 job2 ...  : waits until PID has exited, then ./launch_ns.sh CPU TAG jobs
cd "$(dirname "$0")"
pid=$1; shift
nohup setsid bash -c 'while kill -0 '"$pid"' 2>/dev/null; do sleep 10; done; exec ./launch_ns.sh "$@"' waiter "$@" > logs/wait_$2.out 2>&1 < /dev/null &
echo "$! waiter: after $pid ends, launch_ns $*" >> pids.txt
