#!/bin/bash
# Launch the four node-value jobs (two primes x two node ranges).
# Usage: bash code/run_nodes.sh C1 C2 C3 C4   (four assigned CPU numbers)
# Each job: one core (taskset), single thread, 32 GB resident cap, survives logout.
cd ~/rk_chk_o14r4_b || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1
JL=~/.juliaup/bin/julia
P1=2147483629
P2=1073741789
mkdir -p runs logs
launch () { # core prime first last tag
  nohup setsid systemd-run --user --scope -p MemoryMax=32G -p MemorySwapMax=0 \
    taskset -c $1 $JL --project=env_gb code/nodes.jl $2 $3 $4 runs/nodes_$2_$5.txt \
    > logs/nodes_$2_$5.log 2>&1 < /dev/null &
  echo "$! core=$1 prime=$2 range=[$3,$4) tag=$5" >> pids.txt
}
[ $# -eq 4 ] || { echo 'give four CPU numbers'; exit 1; }
launch $1 $P1 2 10052 a
launch $2 $P1 10052 20102 b
launch $3 $P2 2 10052 a
launch $4 $P2 10052 20102 b
