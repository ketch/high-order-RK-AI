#!/bin/bash
# usage: seq.sh CPU JOBFILE   (each JOBFILE line: LOGNAME|ENV assignments|branch10.jl arguments; run in sequence)
W=$(cd "$(dirname "$0")/.." && pwd)
cpu=$1; jobs=$2
nohup setsid bash -c "cd $W && ulimit -v 33554432 && export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 && while IFS='|' read -r log envs args; do [ -z \"\$log\" ] && continue; env \$envs taskset -c $cpu $HOME/.juliaup/bin/julia --project=env code/branch10.jl \$args > logs/\$log 2>&1; done < $jobs" > "$W/logs/seq_$cpu.out" 2>&1 < /dev/null &
echo "$! seq_$cpu $jobs" >> "$W/pids.txt"
