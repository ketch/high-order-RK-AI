#!/bin/bash
# usage: launch_var.sh CORE K B MACRO TAG   (one warm-started beam run, seed 1; MACRO e.g. 2,3,4,5,6,7,8)
CORE=$1; K=$2; B=$3; M=$4; TAG=$5
cd ~/rk_constants_diag/gs
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 GS_MACRO=$M
echo "start $TAG $(date +%FT%T)" >> logs/progress.txt
systemd-run --user --scope -q -p MemoryMax=16G -p MemorySwapMax=0 taskset -c $CORE /usr/bin/time -f "$TAG %e s maxRSS %M KB" $HOME/rk_gamesearch2/venv/bin/python warm.py opening/op20.json $K $B 1 1.0 1,2,3 -1 2 1 1 res/$TAG.json > logs/$TAG.log 2>&1
echo "end $TAG $(date +%FT%T)" >> logs/progress.txt
