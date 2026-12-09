#!/bin/bash
# Run several psearch.jl jobs one after another on one core (workstation, in ~/rk_parallel).
# Usage: ./queue.sh CORE NAME JOBFILE   (JOBFILE: one line of psearch.jl arguments per job)
# The whole queue runs detached in one memory-capped scope; "NAME PID CORE" (PID of the queue's bash)
# is appended to pids.txt by this launcher only.
core=$1; name=$2; jobs=$3
cd ~/rk_parallel
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 TRIJAC=~/rk_parallel/trijac_kernel.jl TABDIR=~/rk_parallel/tables
nohup setsid systemd-run --user --scope -p MemoryMax=3G -p MemorySwapMax=0 \
  taskset -c "$core" bash -c "while read -r line; do [ -z \"\$line\" ] && continue; echo \"== \$line\"; ~/.juliaup/bin/julia -t1 --project=\$HOME/rk_julia/jlenv_ns psearch.jl \$line; done < $jobs; echo QUEUE_DONE" \
  > "run_$name.out" 2>&1 < /dev/null &
echo "$name $! $core $(date +%FT%T) queue" >> pids.txt
