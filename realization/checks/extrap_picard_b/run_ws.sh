#!/bin/bash
# Workstation launcher (check B): runs a list of searches sequentially on one core.
# usage: run_ws.sh CORE NAME  (jobs listed below by NAME)
cd ~/rk_extrap_b
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
CORE=$1; NAME=$2
N8=1,2,3,4,5,6,7,8; N9=1,2,3,4,5,6,7,8,9
run() { taskset -c $CORE python3 -u skel_search_b.py "$@"; }
if [ "$NAME" = A ]; then
  run 8 16 2,4,6,8 branch reduced        # positive control: GBS(2,4,6,8) must be feasible
  run 7 11 $N8 author reduced
  run 7 12 $N8 author reduced
  run 7 11 $N8 branch reduced
  run 7 12 $N8 branch reduced
  run 8 14 $N9 author reduced 0 2
  run 8 14 $N9 branch reduced 0 2
fi
if [ "$NAME" = B ]; then
  run 8 14 $N9 author reduced 1 2
  run 8 14 $N9 branch reduced 1 2
fi
echo DONE
