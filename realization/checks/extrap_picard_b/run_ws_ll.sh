#!/bin/bash
# Workstation launcher (check B), last-layer tests; waits for the earlier job WAITPID on the same core to end.
# usage: run_ws_ll.sh CORE NAME WAITPID
cd ~/rk_extrap_b
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MAXNFEV=3000
CORE=$1; NAME=$2; WAITPID=$3
while kill -0 $WAITPID 2>/dev/null; do sleep 20; done
run() { taskset -c $CORE python3 -u lastlayer_b.py "$@"; }
if [ "$NAME" = C ]; then
  run 8 1 trunc 6 11      # positive control
  run 8 2 odd 20 12
fi
if [ "$NAME" = D ]; then
  run 6 1 odd 10 13
  run 8 4 odd 8 14
fi
echo DONE
