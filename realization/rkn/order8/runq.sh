#!/bin/bash
# Run a queue of msolve jobs on one core: runq.sh CORE PRIME TL QUEUEFILE [MEM]
# QUEUEFILE lines: "name p n lin|full flags"; output ms/<name>_<prime>.{ms,out,log}, summary ms/summary_<prime>.log
core=$1; PR=$2; TL=$3; Q=$4; MM=${5:-30G}
cd ~/rk_rkn_o8
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
while read -r name p n mode flags; do
  [ -z "$name" ] && continue
  f=${name}_$PR
  [ -s ms/$f.out ] && continue
  taskset -c $core python3 gen8.py $p $n $mode $PR ms/$f.ms $flags > ms/$f.gen 2>&1
  s=$(date +%s)
  systemd-run --user --scope -q -p MemoryMax=$MM -p MemorySwapMax=0 taskset -c $core /usr/bin/time -v timeout $TL ~/rk_msolve/inst/bin/msolve -g 2 -t 1 -f ms/$f.ms -o ms/$f.out > ms/$f.log 2>&1
  rc=$?; e=$(date +%s)
  res=$(tail -c 12 ms/$f.out 2>/dev/null | tr -d '\n ')
  nb=$(grep -h 'length of basis' ms/$f.out 2>/dev/null | tr -s ' ')
  echo "$f rc=$rc time=$((e-s))s $nb tail=$res $(grep -h 'Maximum resident' ms/$f.log | tr -s ' \t' ' ') | $(cat ms/$f.gen)" >> ms/summary_$PR.log
done < $Q
echo "QUEUE $Q DONE $(date +%T)" >> ms/summary_$PR.log
