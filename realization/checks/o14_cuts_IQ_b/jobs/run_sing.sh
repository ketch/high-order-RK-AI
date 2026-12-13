#!/bin/bash
# usage: run_sing.sh CPU MEM FILE.sing   (Singular, one core, resident memory capped)
cd ~/rk_cuts_IQ_b
exec systemd-run --user --scope -q -p MemoryMax=$2 -p MemorySwapMax=0 taskset -c $1 ~/rk_proofcheck/sing/bin/Singular -q $3
