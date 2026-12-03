#!/bin/bash
# usage: run_ms.sh CPU MEMKB TIMEOUT name [char]   (run from ~/rk_proofcheck/ms)
# Runs msolve -g 2 single-threaded, pinned, with a virtual-memory cap; records time/peak memory.
cpu=$1; mem=$2; to=$3; name=$4; ch=${5:-0}
src=$name.ms; tag=$name
if [ "$ch" != "0" ]; then tag=${name}_p$ch; sed "2s/.*/$ch/" $name.ms > $tag.ms; src=$tag.ms; fi
( ulimit -v $mem; /usr/bin/time -v timeout $to taskset -c $cpu ~/rk_msolve/inst/bin/msolve -f $src -o $tag.out -g 2 -t 1 -v 1 ) > $tag.log 2>&1
echo "$tag exit=$? $(grep -E 'Elapsed' $tag.log | sed 's/.*: //') maxrss_kB=$(grep 'Maximum resident' $tag.log | sed 's/.*: //') prime=$(grep -m1 -E 'Initial prime|prime' $tag.log | head -1) result=$(sed -n '/#---/,$p' $tag.out 2>/dev/null | tail -n +2 | grep -v '^#' | head -c 60 | tr '\n' ' ')"
