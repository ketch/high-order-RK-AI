#!/bin/bash
# usage: run_ms_queue.sh CORE TIMEOUT_S file1.ms file2.ms ...   (run on the workstation, in the folder with the .ms files)
# Each msolve job: pinned to CORE, single thread (-t 1), resident memory capped at 16G, wall-clock TIMEOUT_S.
core=$1; to=$2; shift 2
for f in "$@"; do
  b=${f%.ms}
  /usr/bin/time -v -o $b.time taskset -c $core systemd-run --user --scope -q -p MemoryMax=16G -p MemorySwapMax=0 \
     timeout $to $HOME/rk_msolve/inst/bin/msolve -g 2 -t 1 -f $f -o $b.gb > $b.log 2>&1
  echo "$f exit=$? $(date +%T)" >> queue_core$core.txt
done
echo DONE >> queue_core$core.txt
