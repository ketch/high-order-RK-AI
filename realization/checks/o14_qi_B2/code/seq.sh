#!/bin/bash
# usage: seq.sh CPU JOBFILE   (each line: LOG|ENVS|script.jl args...) ; runs the jobs one after another on CPU
cd ~/rk_o14_qi_B2 || exit 1
cpu=$1; jf=$2
while IFS='|' read -r log envs args; do
  [ -z "$log" ] && continue
  echo "start $log $(date +%F_%T)"
  bash -c "ulimit -v 33554432 && export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=1 $envs && exec taskset -c $cpu ~/.juliaup/bin/julia --project=env $args" > ~/rk_o14_qi_B2/logs/$log 2>&1 < /dev/null
  echo "end $log $(date +%F_%T) status $?"
done < "$jf"
