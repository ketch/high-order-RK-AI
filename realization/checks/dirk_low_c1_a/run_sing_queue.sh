#!/bin/bash
# usage: run_sing_queue.sh CORE TIMEOUT_S SINGULAR file1.sing ...  (workstation; Singular std over Q, 8G resident cap)
core=$1; to=$2; S=$3; shift 3
for f in "$@"; do
  b=${f%.sing}
  /usr/bin/time -v -o $b.time taskset -c $core systemd-run --user --scope -q -p MemoryMax=8G -p MemorySwapMax=0 \
     timeout $to $S -q $f > $b.out 2>&1
  echo "$f exit=$? $(date +%T)" >> sing_queue_core$core.txt
done
echo DONE >> sing_queue_core$core.txt
