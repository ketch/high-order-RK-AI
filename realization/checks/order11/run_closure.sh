#!/bin/bash
# bash run_closure.sh BINARY SET     arguments of the binary: p e eps m k mode N seed [exc] [tri]
CL=$1
run(){ "$CL" "$@" || exit 1; }
case $2 in
controls) # one degree lower; exceptional row allowed; D only triangular: the required rank must be reached
 for m in 0 1 2; do run 11 1 0 $m 3 0 0 1; run 11 1 1 $m 4 0 0 1; done
 for p in 11 13 101; do run $p 1 0 0 4 1 2000 1 1; run $p 1 0 2 4 1 2000 1 1; run $p 1 0 0 4 1 500 1 0 1; done;;
type0) for m in 0 1; do run 7 1 0 $m 4 0 0 1; done; for m in 0 1 2 3 5; do run 11 1 0 $m 4 0 0 1; done; for m in 0 1 2 3 7; do run 13 1 0 $m 4 0 0 1; done
 run 17 1 0 0 4 0 0 1; run 17 1 0 1 4 0 0 1; run 19 1 0 0 4 0 0 1
 for m in 0 1; do run 7 2 0 $m 4 1 5000 1; run 11 2 0 $m 4 1 5000 2; run 13 2 0 $m 4 1 5000 3; run 251 1 0 $m 4 1 5000 4; done;;
type1) run 7 1 1 0 5 0 0 1; for m in 0 1 2 3; do run 11 1 1 $m 5 0 0 1; done; for m in 0 1 2 3 6; do run 13 1 1 $m 5 0 0 1; done
 run 17 1 1 0 5 0 0 1; run 17 1 1 1 5 0 0 1; run 19 1 1 0 5 0 0 1
 for m in 0 1; do run 11 2 1 $m 5 1 1000 2; run 13 2 1 $m 5 1 1000 3; run 251 1 1 $m 5 1 1000 4; done; run 7 2 1 0 5 1 2000 1;;
*) exit 2;;
esac
echo DONE $2
