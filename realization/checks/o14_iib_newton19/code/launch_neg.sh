#!/bin/bash
# launch.sh NAME CPU MEM CODEDIR "ENVVARS" ARGS...   (one Newton-centre job, memory-capped, pinned, detached)
name=$1; cpu=$2; mem=$3; codedir=$4; envs=$5; shift 5
W=~/rk_o14_iib_newton19
nohup setsid bash -c "cd $W && exec systemd-run --user --scope -q -p MemoryMax=$mem -p MemorySwapMax=0 env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 JULIA_NUM_THREADS=1 $envs /usr/bin/time -v taskset -c $cpu $HOME/.juliaup/bin/julia --project=env $codedir/newton.jl data/C_perturbed.txt Xmajor $*" > $W/logs/$name.log 2>&1 < /dev/null &
echo "$name $! $(date +%F_%T)" >> $W/pids.txt
