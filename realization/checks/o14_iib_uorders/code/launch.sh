#!/bin/bash
# usage: launch.sh CPU LOGNAME "ENV=.. ENV=.." branch10u.jl-arguments...
# Runs code/branch10u.jl in the work folder (~/rk_o14_uorders on the workstation: code/ = round10_b's code plus
# branch10u.jl, data/C.txt = our curve, env/ = round10_b's Julia environment), single-threaded, pinned, memory
# capped at 32G (resident, no swap); /usr/bin/time -v appends the peak resident memory to the log. PID in pids.txt.
W=$HOME/rk_o14_uorders
cpu=$1; log=$2; envs=$3; shift 3
args=""
for a in "$@"; do args="$args '$a'"; done
nohup setsid systemd-run --user --scope -q -p MemoryMax=32G -p MemorySwapMax=0 bash -c "cd $W && export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 $envs && exec taskset -c $cpu /usr/bin/time -v $HOME/.juliaup/bin/julia --project=env code/branch10u.jl $args" > "$W/logs/$log" 2>&1 < /dev/null &
echo "$! $log" >> "$W/pids.txt"
