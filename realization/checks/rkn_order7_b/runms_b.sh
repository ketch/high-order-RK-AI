#!/bin/bash
# Usage: runms_b.sh CORE NAME...   (run from the workstation folder holding ms/; results in out/, logs/)
# Each msolve run: current-source build, 1 thread, pinned to CORE, memory cap 8G (resident, no swap), 3600 s limit.
CORE=$1; shift
MS=$HOME/rk_msolve/inst/bin/msolve
mkdir -p out logs
for N in "$@"; do
  START=$(date +%s)
  systemd-run --user --scope -q -p MemoryMax=8G -p MemorySwapMax=0 \
    env OMP_NUM_THREADS=1 taskset -c $CORE timeout 3600 /usr/bin/time -v $MS -t 1 -g 2 -f ms/$N.ms -o out/$N.out \
    > logs/$N.msolve.log 2>&1
  RC=$?
  END=$(date +%s)
  RES=$(head -c 300 out/$N.out 2>/dev/null | tr '\n' ' ')
  PEAK=$(grep "Maximum resident" logs/$N.msolve.log | awk '{print $NF}')
  echo "$N rc=$RC time=$((END-START))s peakKB=$PEAK result: ${RES:0:120}" >> logs/summary_core$CORE.log
done
echo DONE >> logs/summary_core$CORE.log
