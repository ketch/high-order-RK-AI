#!/bin/bash
# usage: msrun.sh TIMEOUT P "p widths" ...  : generate c-free system mod P, run msolve -g 2 (1 thread), log time and basis length
T=$1; P=$2; shift 2
for spec in "$@"; do
  set -- $spec; f=ms/p$1_w${2//,/}_P$P.ms
  [ -f $f ] || python3 gen_ms.py $1 $2 $P $f
  s0=$(date +%s)
  /usr/bin/time -v timeout $T ~/rk_msolve/inst/bin/msolve -t 1 -g 2 -f $f -o $f.out > $f.log 2>&1; rc=$?
  s1=$(date +%s)
  echo "$spec P=$P rc=$rc secs=$((s1-s0)) maxrss_kB=$(grep "Maximum resident" $f.log | awk "{print \$NF}") basis: $(grep -A2 "length of basis" $f.out 2>/dev/null | tr "\n" " ")"
done
