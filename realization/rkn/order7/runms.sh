#!/bin/bash
# usage: runms.sh CORE TIMELIMIT_S PRIME NAME...   msolve (current-source build) on ms/NAME_PRIME.ms, one at a time
# result line appended to logs/ms_PRIME.log: name rc time basis-length last-bytes maxRSS
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd ~/rk_rkn_o7
core=$1; TL=$2; pr=$3; shift 3
MS=~/rk_msolve/inst/bin/msolve
for nm in "$@"; do
  f=ms/${nm}_$pr
  [ -s $f.out ] && continue
  t0=$(date +%s)
  systemd-run --user --scope -q -p MemoryMax=16G -p MemorySwapMax=0 taskset -c $core /usr/bin/time -v timeout $TL $MS -t 1 -g 2 -f $f.ms -o $f.out > $f.log 2>&1
  rc=$?
  echo "$nm p=$pr rc=$rc $(( $(date +%s) - t0 ))s $(date +%T) $(grep -h 'length of basis' $f.out | tr -s ' ') last=[$(tail -c 40 $f.out | tr -d '\n' | tr -s ' ')] $(grep -h 'Maximum resident' $f.log | tr -s ' \t' ' ')" >> logs/ms_$pr.log
done
