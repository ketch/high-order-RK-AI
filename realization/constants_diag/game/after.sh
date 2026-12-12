#!/bin/bash
# usage: after.sh PID CORE K...  waits until PID has exited, then runs launch.sh CORE K...
while kill -0 $1 2>/dev/null; do sleep 30; done
shift; exec ./launch.sh "$@"
