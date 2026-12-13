#!/bin/bash
# usage (workstation, detached by the caller): code/run_sing_batch.sh CPU MEM file1.sing file2.sing ...
# runs the Singular scripts one after another; log of each in logs/<basename>.log
W=$HOME/rk_o14_qi_B1_b; cd $W
cpu=$1; mem=$2; shift 2
for f in "$@"; do
  b=$(basename $f .sing)
  systemd-run --user --scope -q -p MemoryMax=$mem -p MemorySwapMax=0 taskset -c $cpu /usr/bin/time -v $HOME/rk_proofcheck/sing/bin/Singular -q $f > logs/$b.log 2>&1
done
