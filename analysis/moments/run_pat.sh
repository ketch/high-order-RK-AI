#!/bin/bash
# Manager: (5,5) zero-pattern elimination runs, 11 cores, 8 GB and 30 min each.
cd ~/rk_moments
CPUS=(0 1 2 4 5 6 7 60 61 62 63)
ls pat_*.ms > patlist.txt
for w in $(seq 0 10); do
  ( i=0; while read f; do
      if [ $((i % 11)) -eq $w ]; then n=${f%.ms}
        systemd-run --user --scope -q -p MemoryMax=8G -p MemorySwapMax=0 taskset -c ${CPUS[$w]} timeout 1800 ~/rk_msolve/inst/bin/msolve -f $f -o $n.out -e 15 -g 2 -t 1 > $n.log 2>&1
        echo "$n exit $?" >> pat_summary.txt
      fi; i=$((i+1)); done < patlist.txt ) &
done
wait; echo PAT_DONE >> pat_summary.txt
