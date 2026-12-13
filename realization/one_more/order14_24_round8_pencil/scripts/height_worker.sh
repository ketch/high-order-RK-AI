#!/bin/sh
# usage: height_worker.sh PRIMELIST
# Pulls primes from PRIMELIST (claim = atomic mkdir in claims/), runs ChatGPT's `run_all.sh WORK height P` for each
# in the CBLAS work directory (probe-P is written there), one at a time; per-prime log with /usr/bin/time -v in
# hlogs/job-P.log. A failure is recorded in hlogs/failures. Started by launch.sh (pinning, memory cap, environment).
R=$HOME/rk_o14_round8_pencil
. $R/env.sh
H=$R/work_cblas
mkdir -p $R/claims $R/hlogs
while read -r p; do
  mkdir $R/claims/$p 2>/dev/null || continue
  /usr/bin/time -v sh $S/run_all.sh $H height $p > $R/hlogs/job-$p.log 2>&1 || echo "FAIL $p" >> $R/hlogs/failures
done < "$1"
