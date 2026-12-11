#!/bin/bash
# chain.sh PID cmd...: wait until process PID has exited, then run cmd
pid=$1; shift
while kill -0 $pid 2>/dev/null; do sleep 30; done
"$@"
