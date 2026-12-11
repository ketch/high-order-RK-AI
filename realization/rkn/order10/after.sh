#!/bin/bash
# usage: after.sh PID cmd...   wait until PID has exited, then run cmd
pid=$1; shift
while kill -0 $pid 2>/dev/null; do sleep 10; done
exec "$@"
