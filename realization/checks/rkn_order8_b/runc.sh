#!/bin/bash
# Usage: runc.sh CORE JOBLIST   (run from the workstation folder; inputs mine_p3/NAME.ms; outputs out/, logs/)
# Several workers (one per core) share JOBLIST through the counter file next.txt (flock). Each msolve run: current-source
# build, 1 thread, pinned to CORE, resident memory cap 30G without swap, 3600 s limit.
CORE=$1; LIST=$2
MS=$HOME/rk_msolve/inst/bin/msolve
mkdir -p out logs
while true; do
  K=$(flock next.lock bash -c 'k=$(cat next.txt); echo $((k+1)) > next.txt; echo $k')
  NAME=$(sed -n "${K}p" "$LIST")
  [ -z "$NAME" ] && break
  START=$(date +%s)
  systemd-run --user --scope -q -p MemoryMax=30G -p MemorySwapMax=0 \
    env OMP_NUM_THREADS=1 taskset -c "$CORE" timeout 3600 /usr/bin/time -v "$MS" -t 1 -g 2 -f "mine_p3/$NAME.ms" \
    -o "out/$NAME.out" > "logs/$NAME.msolve.log" 2>&1 &
  echo "$! $NAME core$CORE" >> pids_msolve.txt
  wait $!
  RC=$?
  END=$(date +%s)
  RES=$(tr '\n' ' ' < "out/$NAME.out" 2>/dev/null | head -c 200)
  PEAK=$(grep "Maximum resident" "logs/$NAME.msolve.log" | awk '{print $NF}')
  echo "$NAME core=$CORE rc=$RC time=$((END-START))s peakKB=$PEAK result: $RES" >> logs/summary.log
done
echo "worker core $CORE DONE $(date)" >> logs/summary.log
