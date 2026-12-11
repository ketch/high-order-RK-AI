#!/bin/bash
# singq.sh CORE TL name...: run Singular std over Q on sing/<name>.sing, one after another
core=$1; TL=$2; shift 2
cd ~/rk_rkn_o8
S=$HOME/rk_proofcheck/sing/bin/Singular
for nm in "$@"; do
  s=$(date +%s)
  systemd-run --user --scope -q -p MemoryMax=30G -p MemorySwapMax=0 taskset -c $core /usr/bin/time -v timeout $TL $S -q sing/$nm.sing > sing/$nm.out 2>&1
  rc=$?; e=$(date +%s)
  echo "$nm rc=$rc time=$((e-s))s $(grep -h RESULT sing/$nm.out) $(grep -h 'Maximum resident' sing/$nm.out | tr -s ' \t' ' ')" >> sing/summary_Q.log
done
