#!/bin/bash
# launch.sh NAME CORES "cmd with {i}" : one process per core on the workstation, memory cap 6 GB each, PIDs in NAME.pids
cd ~/rk_moderate_dirk; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
: > $1.pids
for i in $2; do cmd="${3//\{i\}/$i}"; ( ulimit -v 6291456; nohup setsid taskset -c $i $cmd > $1_$i.log 2>&1 < /dev/null & echo $! >> $1.pids ); done
