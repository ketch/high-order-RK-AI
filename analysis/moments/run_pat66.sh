#!/bin/bash
# Manager: (6,6) zero-pattern emptiness runs, 11 cores, 8 GB and 30 min each.
cd ~/rk_moments
CPUS=(0 1 2 4 5 6 7 60 61 62 63)
ls pat66_*.ms > patlist66.txt
for w in $(seq 0 10); do
  ( i=0; while read f; do
      if [ $((i % 11)) -eq $w ]; then n=${f%.ms}
        systemd-run --user --scope -q -p MemoryMax=8G -p MemorySwapMax=0 taskset -c ${CPUS[$w]} timeout 3600 ~/rk_msolve/inst/bin/msolve -f $f -o $n.out -g 2 -t 1 > $n.log 2>&1
        echo "$n exit $?" >> pat66_summary.txt
      fi; i=$((i+1)); done < patlist66.txt ) &
done
wait; echo PAT_DONE >> pat66_summary.txt
