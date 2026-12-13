#!/bin/bash
# usage: run_target.sh workdir target...
. $HOME/rk_cgpt_o14_r8_a/env.sh
ulimit -v 8000000
cd $HOME/rk_cgpt_o14_r10_a/src/bb/round10
W=$1; shift
for t in "$@"; do
  echo "=== target $t"
  /usr/bin/time -v sh run_all.sh $W $HOME/rk_cgpt_o14_r10_a/r8 $t || { echo "FAILED $t"; exit 1; }
done
