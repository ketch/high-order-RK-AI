#!/bin/sh
# usage: msolve_trial.sh LEFT RIGHT LP RP SECONDS  -- input from the driver (pair_input.py, prime 1000003,
# reduced coefficients), msolve f5216f9 with run_pair.py flags, resident cap 30G via systemd scope, no ulimit -v.
. $HOME/rk_o14_round5_runs/env.sh
cd $HOME/rk_o14_round5_runs/msolve
tag=$1-$2-$3-$4-1000003
sh $D input $W $1 $2 $3 $4 > $tag.ms
/usr/bin/grep -q "(" $tag.ms && { echo "parenthesis in input"; exit 3; }
head -c 300 $tag.ms | head -2 | cut -c1-200
t0=$(date +%s)
systemd-run --user --scope -p MemoryMax=30G -p MemorySwapMax=0 /usr/bin/time -v timeout $5 $MSOLVE -t 1 --random-seed 131 -g 2 -v 1 -f $tag.ms -o $tag.out > $tag.log 2>&1
rc=$?
echo "$tag exit $rc seconds $(( $(date +%s)-t0 ))"
[ -s $tag.out ] && tail -c 200 $tag.out
/usr/bin/grep -E "Maximum resident|Exit status" $tag.log
