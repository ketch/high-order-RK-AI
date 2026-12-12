#!/bin/bash
# Check B: run msolve on all inputs in ms/ (workstation), one at a time, pinned to one core,
# resident memory capped at 16 GB; peak memory from /usr/bin/time -v.
# usage: run_ms_b.sh CORE   (run from the folder that contains ms/)
CORE=$1
MS=~/rk_msolve/inst/bin/msolve
cd ms
for f in p5s4_*.ms p6s5_inv11_*.ms p6s5_free_*.ms; do
  base=${f%.ms}
  echo "=== $f  start $(date +%T)"
  timeout 1800 systemd-run --user --scope -q -p MemoryMax=16G -p MemorySwapMax=0 \
    /usr/bin/time -v taskset -c $CORE $MS -g 2 -t 1 -f $f -o $base.gb > $base.out 2> $base.time
  echo "exit $?  end $(date +%T)  $(grep -E 'Maximum resident' $base.time)"
  echo "GB head: $(head -c 300 $base.gb | tr '\n' ' ')"
done
echo ALLDONE
