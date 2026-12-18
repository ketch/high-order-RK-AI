#!/bin/bash
# msq.sh FILE..: msolve (build from current source) modulo the prime in each file, reduced Groebner basis, one after the other, 1800 s each
for f in "$@"; do echo "=== $f"; /usr/bin/time -v timeout 1800 ~/rk_msolve/inst/bin/msolve -g 2 -t 1 -f $f -o $f.out 2> $f.time; echo "exit $?"; /usr/bin/grep -h "Maximum resident\|Elapsed" $f.time; head -c 400 $f.out | tail -c 250; echo; done
