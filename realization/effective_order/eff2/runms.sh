#!/bin/bash
# usage: runms.sh name core  (msolve -g 1, one thread, 24 h limit; memory cap set by the calling systemd-run scope)
cd ~/rk_effective/eff2/gen/eff2/ms
export OMP_NUM_THREADS=1
start=$(date +%s)
timeout 24h taskset -c $2 /usr/bin/time -v ~/rk_msolve/inst/bin/msolve -t 1 -g 1 -f $1.ms -o out_$1.txt > log_$1.txt 2>&1
echo "exit $? seconds $(( $(date +%s) - start ))" >> log_$1.txt
