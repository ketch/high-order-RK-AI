#!/bin/bash
# usage: ms_ctrl.sh TIMEOUT P "p widths" ...   (generate the c-free system mod P and run msolve -g 2 on it)
T=$1; P=$2; shift 2
for spec in "$@"; do
  set -- $spec; f=ms/p$1_w${2//,/}_P$P.ms
  python3 gen_ms.py $1 $2 $P $f || continue
  s0=$(date +%s.%N)
  timeout $T msolve -t 1 -g 2 -f $f -o $f.out > $f.log 2>&1; rc=$?
  s1=$(date +%s.%N)
  echo "$spec P=$P rc=$rc time=$(echo "$s1 - $s0" | bc) out: $(tr -d '\n' < $f.out | cut -c1-100)"
done
